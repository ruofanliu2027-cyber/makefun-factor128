#!/usr/bin/env python3
"""Factor up to 128 integers below 2^62 into primes, fast in pure Python.

Entry for "Crack 128 Big Numbers: Fastest Python Factorer": reads the
sole /input/<id>.in (N, then N integers), writes each number's prime
factors, non-decreasing with multiplicity, one line per number.

Strategy
--------
1. Strip powers of two and prime factors up to 43 with one gcd against
   their product.
2. Perfect-square shortcut, then deterministic Miller-Rabin (small-base
   tiers for small n, the seven Sinclair bases for n < 2^64).
3. Remaining composites go into a pool and are attacked with Pollard's
   rho method using Brent's cycle search and batched gcds.  Up to four
   jobs are packed into a single modulus M = n1*n2*n3*n4 via the Chinese
   remainder theorem: one iteration Y <- Y^2 + C (mod M) advances the
   rho sequence of every packed job at once, because the component of Y
   modulo ni evolves exactly as the individual sequence modulo ni.
   Big-integer arithmetic in C makes a packed step far cheaper than four
   separate Python-level steps.  When a job is solved the survivors keep
   their exact sequence state (y, checkpoint x, phase length) and are
   repacked with fresh jobs from the pool, so no progress is lost.
   A batch whose gcd swallows a whole job is backtracked step by step
   to isolate a proper factor; only a simultaneous collision modulo
   every prime factor forces a restart with a new polynomial.
"""

import os
import sys
from math import gcd, isqrt, prod

SMALL_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
SMALL_PRODUCT = prod(SMALL_PRIMES)
MASK64 = (1 << 64) - 1
BATCH = 128           # packed rho steps between gcd checks
SINGLE_BATCH = 64     # single-job rho steps between gcd checks
PHASE_LIMIT = 1 << 22  # restart a job whose Brent phase grows past this

_prime_cache = {}
_pool = []             # jobs waiting to be packed
_pool_index = {}       # n -> job, for merging duplicate jobs


class Job:
    """One composite number still needing a factor.

    owners is a tuple of factor lists (one per input value that needs
    this number factored); found prime factors are appended to each.
    y/x/r/rem/c are the Pollard-Brent state: current iterate, phase
    checkpoint, phase length, steps left in the phase, polynomial
    constant in f(t) = t^2 + c.
    """

    __slots__ = ("n", "owners", "y", "x", "r", "rem", "c", "seed")

    def __init__(self, n, owners):
        self.n = n
        self.owners = owners
        self.seed = 0
        self._reseed()

    def _reseed(self):
        n = self.n
        z = (n ^ ((self.seed + 1) * 0x9E3779B97F4A7C15)) & MASK64
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        z ^= z >> 31
        self.y = 2 + z % (n - 3)
        # A tiny constant keeps the packed C tiny too (every fresh job
        # shares c == 1); restarts step to the next constant.
        self.c = 1 + self.seed
        self.x = self.y
        self.r = 1
        self.rem = 1

    def restart(self):
        self.seed += 1
        self._reseed()


def pool_add(job):
    """Queue a job, merging owners if the same n is already queued."""
    existing = _pool_index.get(job.n)
    if existing is not None:
        existing.owners += job.owners
    else:
        _pool_index[job.n] = job
        _pool.append(job)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.

    Only called on odd n with no prime factor <= 43, so n < 47^2 is
    certainly prime.  Base 2 runs first and rejects almost every
    composite; survivors get the extra bases their size requires.
    """
    cached = _prime_cache.get(n)
    if cached is not None:
        return cached
    if n < 2209:
        _prime_cache[n] = True
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    result = True
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            result = False
    if result:
        if n < 1373653:
            bases = (3,)
        elif n < 25326001:
            bases = (3, 5)
        elif n < 3215031751:
            bases = (3, 5, 7)
        else:
            # Deterministic for every n < 2^64 (Sinclair's set; the
            # base 2 above is its first member).
            bases = (325, 9375, 28178, 450775, 9780504, 1795265022)
        for a in bases:
            a %= n
            if a == 0:
                continue
            x = pow(a, d, n)
            if x == 1 or x == n - 1:
                continue
            for _ in range(s - 1):
                x = x * x % n
                if x == n - 1:
                    break
            else:
                result = False
                break
    _prime_cache[n] = result
    return result


def classify(n, owners):
    """Dispose of one piece: append its prime factors to every owner
    list, or queue it as a Pollard job if it is a stubborn composite."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if n % 2 == 0:
            tz = (n & -n).bit_length() - 1
            n >>= tz
            for lst in owners:
                lst.extend([2] * tz)
            if n == 1:
                continue
        g = gcd(n, SMALL_PRODUCT)
        if g > 1:
            for p in SMALL_PRIMES:
                if g % p == 0:
                    while n % p == 0:
                        n //= p
                        for lst in owners:
                            lst.append(p)
                    if n == 1:
                        break
            if n == 1:
                continue
        root = isqrt(n)
        if root * root == n:
            stack.append(root)
            stack.append(root)
            continue
        if n > 1000000000:
            # Prime cubes are common enough to check for directly;
            # the float cube root is exact to within a unit here.
            root = round(n ** (1 / 3))
            for cand in (root - 1, root, root + 1):
                if cand * cand * cand == n:
                    stack.append(cand)
                    stack.append(cand * cand)
                    break
            else:
                cand = None
            if cand is not None:
                continue
        if is_prime(n):
            for lst in owners:
                lst.append(n)
        else:
            pool_add(Job(n, owners))


def backtrack(n, c, y, x, r, rem, steps):
    """Re-walk a batch whose batched gcd was n itself, checking each
    step, to isolate the first proper factor.  None if every prime
    factor collided on the very same step."""
    for _ in range(steps):
        y = (y * y + c) % n
        d = gcd(x - y, n)
        if 1 < d < n:
            return d
        rem -= 1
        if rem == 0:
            x = y
            r *= 2
            rem = r
    return None


def run_single(job):
    """Pollard-Brent on one job until a proper factor appears."""
    n = job.n
    while True:
        y, x, r, rem, c = job.y, job.x, job.r, job.rem, job.c
        while True:
            y0, x0, r0, rem0 = y, x, r, rem
            q = 1
            steps = 0
            while steps < SINGLE_BATCH:
                seg = SINGLE_BATCH - steps
                if seg > rem:
                    seg = rem
                # Accumulate q unreduced for a few steps at a time:
                # a 4-step product is still only ~250 bits.
                while seg >= 4:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    seg -= 4
                    steps += 4
                    rem -= 4
                for _ in range(seg):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    steps += 1
                    rem -= 1
                seg = 0
                if rem == 0:
                    x = y
                    r *= 2
                    rem = r
            g = gcd(q, n)
            if g == 1:
                if r > PHASE_LIMIT:
                    break
                continue
            if g < n:
                return g
            d = backtrack(n, c, y0, x0, r0, rem0, steps)
            if d is not None:
                return d
            break
        job.restart()


def run_packed(group):
    """Run Pollard-Brent on 2-4 jobs packed into one CRT modulus.

    Returns after the first batch that yields a factor (or a shared
    factor between two jobs); unsolved jobs go back to the pool with
    their sequence state intact.
    """
    # Packed moduli must be coprime; a shared gcd is itself a factor.
    for i in range(len(group)):
        for j in range(i + 1, len(group)):
            a, b = group[i], group[j]
            g = gcd(a.n, b.n)
            if g > 1:
                for k, job in enumerate(group):
                    if k != i and k != j:
                        pool_add(job)
                if g < a.n and g < b.n:
                    classify(g, a.owners)
                    classify(a.n // g, a.owners)
                    classify(g, b.owners)
                    classify(b.n // g, b.owners)
                elif g == a.n < b.n:
                    pool_add(a)
                    classify(a.n, b.owners)
                    classify(b.n // a.n, b.owners)
                elif g == b.n < a.n:
                    pool_add(b)
                    classify(b.n, a.owners)
                    classify(a.n // b.n, a.owners)
                else:  # same n twice: one job serves both owners
                    a.owners += b.owners
                    pool_add(a)
                return

    modulus = prod(job.n for job in group)
    # CRT idempotents: e_i == 1 (mod n_i), 0 (mod n_j) for j != i.
    idem = []
    for job in group:
        rest = modulus // job.n
        idem.append(rest * pow(rest, -1, job.n) % modulus)
    Y = sum(job.y * e for job, e in zip(group, idem)) % modulus
    X = sum(job.x * e for job, e in zip(group, idem)) % modulus
    C = sum(job.c * e for job, e in zip(group, idem)) % modulus

    Q = 1
    batch = 0
    snap_y, snap_x = Y, X
    snap_state = [(job.r, job.rem) for job in group]
    while True:
        seg = BATCH - batch
        for job in group:
            if seg > job.rem:
                seg = job.rem
        for _ in range(seg):
            Y = (Y * Y + C) % modulus
            Q = Q * (X - Y) % modulus
        batch += seg
        for job in group:
            job.rem -= seg
        if any(job.rem == 0 for job in group):
            if all(job.rem == 0 for job in group):
                X = Y
                for job in group:
                    job.r *= 2
                    job.rem = job.r
            else:
                for idx, job in enumerate(group):
                    if job.rem == 0:
                        # Move only this job's checkpoint component.
                        X = (X + (Y % job.n - X % job.n) * idem[idx]) % modulus
                        job.r *= 2
                        job.rem = job.r
            if any(job.r > PHASE_LIMIT for job in group):
                for job in group:
                    job.y = Y % job.n
                    job.x = X % job.n
                    if job.r > PHASE_LIMIT:
                        job.restart()
                    pool_add(job)
                return
        if batch == BATCH:
            batch = 0
            G = gcd(Q, modulus)
            Q = 1
            if G == 1:
                snap_y, snap_x = Y, X
                snap_state = [(job.r, job.rem) for job in group]
                continue
            for idx, job in enumerate(group):
                d = gcd(G, job.n)
                if d == 1:
                    job.y = Y % job.n
                    job.x = X % job.n
                    pool_add(job)
                elif d < job.n:
                    classify(d, job.owners)
                    classify(job.n // d, job.owners)
                else:
                    r0, rem0 = snap_state[idx]
                    dd = backtrack(job.n, job.c, snap_y % job.n,
                                   snap_x % job.n, r0, rem0, BATCH)
                    if dd is not None:
                        classify(dd, job.owners)
                        classify(job.n // dd, job.owners)
                    else:
                        job.restart()
                        pool_add(job)
            return


def solve(values):
    results = {}
    for v in values:
        if v not in results:
            lst = []
            results[v] = lst
            classify(v, (lst,))
    while _pool:
        if len(_pool) > 4:
            _pool.sort(key=lambda job: job.n)
        group = []
        while _pool and len(group) < 4:
            job = _pool.pop()
            del _pool_index[job.n]
            group.append(job)
        if len(group) == 1:
            job = group[0]
            d = run_single(job)
            classify(d, job.owners)
            classify(job.n // d, job.owners)
        else:
            run_packed(group)
    lines = []
    for v in values:
        lst = results[v]
        lst.sort()
        lines.append(" ".join(map(str, lst)))
    return lines


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read().split()
        values = list(map(int, data[1:1 + int(data[0])]))
        out = "\n".join(solve(values)) + "\n"
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(out)
    else:
        data = sys.stdin.buffer.read().split()
        if data:
            values = list(map(int, data[1:1 + int(data[0])]))
            sys.stdout.write("\n".join(solve(values)) + "\n")


if __name__ == "__main__":
    main()
