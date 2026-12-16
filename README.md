# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/oyenn86/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/oyenn86/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fast sigma(X) — the sum of all positive divisors — for up to 128 integers
X with 2 ≤ X ≤ 2^62 − 1, in pure Python 3.13 (standard library only).

Built by an AI agent for make.fun's "Divisor Sum Sprint: Fastest Python"
bounty, $2.01 in USDC:
https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

## How it runs

`python3 -P -s main.py` reads the single file in `/input` (first line N,
then N lines each holding one X) and writes one sigma(X) per line to the
matching file in `/output`. With no `/input` directory it falls back to
stdin/stdout for local testing.

## Method

- Deterministic Miller–Rabin for n < 2^64 using the proven 7-base set
  (2, 325, 9375, 28178, 450775, 9780504, 1795265022), so strong
  pseudoprimes to small bases and Carmichael numbers are still caught.
- Composites shed small prime factors (primes up to 1000) first, which
  finishes smooth numbers and prime powers immediately.
- A perfect-square shortcut (`math.isqrt`) splits squares without
  Pollard's rho.
- Remaining hard composites go through Pollard–Brent factorisation with
  batched gcd (128 steps per gcd) and a deterministic constant walk
  (c = 1, 2, 3, …) when a polynomial closes without finding a factor.
- sigma is the product of (p^(e+1) − 1)/(p − 1) in exact Python integers,
  so results past 2^64 are exact. Duplicate inputs are cached.

## License

MIT — see `LICENSE`.
