# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/karmilanerila/crack-128-big-numbers-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/karmilanerila/crack-128-big-numbers-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) bounty above.

`main.py` factors batches of up to 128 integers below 2^62 into primes,
in pure Python, as fast as it can. It reads the single case file in
`/input` and writes one line of prime factors per number to `/output`.

How it works, cheapest first:

- One batch gcd per number against the primorial of all primes up to
  30000 strips every small prime factor in the whole batch at once.
- A leftover below 30000^2 is necessarily prime; perfect squares and
  cubes split by exact integer roots.
- Deterministic Miller-Rabin (bases 2, 7, 61 below 2^32; the seven
  bases proven below 2^64 above that) decides primality, so strong
  pseudoprimes to small base sets do not slip through.
- Pollard's rho with Brent's cycle search and a gcd every 128 steps
  splits the remaining composites, restarting with the next polynomial
  if a walk ever returns the whole number.
- Duplicate inputs are answered from a cache; the program is fully
  deterministic, with no randomness and no clock.

Run it with `python3 main.py` in the grader layout (`/input/<id>.in`
in, `/output/<id>.out` out).
