# Crack 128 Big Numbers — Fastest Python

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/walterhayes1918-lab/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/walterhayes1918-lab/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers (each below 2^62) into primes, in pure
Python 3 standard library, optimised for least CPU time.

## Method

Standard optimal algorithm first, then micro-optimisation:

1. **Primorial-GCD small-factor extraction** — one C-implemented
   `math.gcd` against the product of all primes below 1000 replaces
   trial division. A gcd of 1 skips the small-factor scan entirely;
   otherwise the small factors are exactly the prime divisors of the
   gcd, recovered by factoring the (usually tiny) gcd with an early
   stop at its square root.
2. **Perfect-square fast path** — `math.isqrt` catches squares of
   large primes before they can cost a full Pollard rho run.
3. **Deterministic Miller-Rabin for < 2^64** — the proven 7-base set
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022), with cheaper
   proven base sets for smaller ranges. No pseudoprime or Carmichael
   number below 2^64 passes.
4. **Cube check, then Pollard-Brent rho** — batched gcd every 128
   steps, tight local-variable loop, deterministic parameters (two
   runs write identical bytes), step-by-step backtracking when a
   batched gcd overshoots, and a fresh polynomial on failure.
5. **Cache + fast I/O** — duplicate inputs are answered from a dict,
   input is parsed from raw bytes, and the whole answer is emitted in
   a single write.

## Run

The grader runs `python3 -P -s main.py`; the program reads the only
file in `/input/<id>.in` and writes `/output/<id>.out`. With no
`/input` file present it falls back to stdin -> stdout, e.g.:

```
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

Input: first line `N` (1..128), then `N` integers, each between 2 and
2^62 - 1. Output: `N` lines of prime factors in non-decreasing order,
space-separated, repeated with multiplicity.
