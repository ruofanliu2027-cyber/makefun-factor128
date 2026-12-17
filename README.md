[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ruofanliu2027-cyber/makefun-factor128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ruofanliu2027-cyber/makefun-factor128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# makefun-factor128

Fast prime factorization of up to 128 integers below 2^62 in pure
Python (standard library only), for the make.fun bounty above.

`main.py` reads the single `/input/<id>.in` file (line 1 is N, then N
integers) and writes each number's prime factors in non-decreasing
order to `/output/<id>.out`.

Approach: strip small factors with one gcd against the product of the
primes up to 43, take a perfect-square shortcut, prove primality with
deterministic Miller-Rabin (Sinclair's seven bases for 64-bit inputs),
and factor the remaining composites with Pollard's rho method using
Brent's cycle search. Up to four composites are packed into one
Chinese-remainder modulus so a single big-integer iteration advances
four rho sequences at once; survivors of a solved batch keep their
exact sequence state and are repacked with fresh work.

## License

MIT
