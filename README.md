# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/seviragrup45/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/seviragrup45/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

Entry for seviragrup45/crack-128-big-numbers. `main.py` (Python 3.13,
standard library only) reads the single `/input/<id>.in` file — N up to
128 integers below 2^62 — and writes each number's prime factors, in
non-decreasing order with multiplicity, to `/output/<id>.out`. With no
`/input` file it falls back to stdin/stdout for local testing.

## How it works

- Trial division by the primes below 1000, grouped so each group's
  product fits in 62 bits: one `gcd` per group replaces one modulo per
  prime, and only groups that share a factor are scanned prime by prime.
- Deterministic Miller-Rabin with tiered proven base sets: (2, 7, 61)
  below 4,759,123,141, (2, 3, 5, 7, 11) below 2,152,302,898,747, and
  the 7-base set proven for all n < 2^64 above that.
- Perfect squares are split instantly with `isqrt`.
- Composite remainders go to Brent's Pollard rho, accumulating the
  difference product 16 steps at a time before reducing mod n and
  taking a gcd, with a short Fermat probe first for close factors.
- If rho runs long (the smaller factor is probably large), one
  Pollard p-1 shot with exponent lcm(1..10000) is tried — the
  exponentiation runs in C via built-in `pow` — before rho resumes.
- Results are cached, so duplicate inputs factor once. Everything is
  deterministic: repeated runs produce byte-identical output.

## Local test

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```
