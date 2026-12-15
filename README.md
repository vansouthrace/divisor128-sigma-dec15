# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/vansouthrace/divisor128-sigma-dec15/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/vansouthrace/divisor128-sigma-dec15/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Computes sigma(X), the sum of all positive divisors, for up to 128
integers X with 2 <= X <= 2^62 - 1, fast enough for a 0.75 s wall cap
including Python startup.

`main.py` reads the only `.in` file in `/input` (or `$MAKEFUN_INPUT_DIR`):
line 1 is N, followed by N integers. It writes N lines to the matching
`.out` file in `/output` (or `$MAKEFUN_OUTPUT_DIR`), line i being
sigma of the i-th input. Python standard library only.

## How it works

Sigma is multiplicative, so each X is factored and combined as a
product over prime powers p^e of (p^(e+1) - 1) / (p - 1), in exact
Python integer arithmetic (sigma can exceed 2^64). Factoring layers:

- Trial division by all primes up to 1000 strips small factors, which
  fully resolves smooth inputs and shrinks the rest.
- A perfect-square split handles prime squares and even powers
  instantly instead of leaving them to the rho search.
- Deterministic Miller-Rabin with the known 7-base set (valid for all
  n < 2^64) recognises large primes, including pseudoprime and
  Carmichael traps, with no probabilistic error.
- Pollard-Brent rho with batched gcd splits the remaining composites;
  the polynomial constant and start are seeded deterministically from
  n and re-rolled whenever a run fails, so output is identical on
  every run. Recursion factors each piece until all are prime.
- All inputs are factored together, not one by one: composite
  residuals are packed up to eight at a time into a single residue
  modulo their product via CRT, so one big-integer step advances
  eight rho sequences at once (largest first, so easy groups are not
  held up by a hard member). Residuals that share a factor cannot be
  packed, but that shared factor is itself a split; overshoots are
  replayed step by step, and anything stubborn falls back to a
  single-number rho with a fresh polynomial.

Duplicate inputs are cached, so repeats cost one lookup.

## Example

Input:

```
3
12
999999937
1000000016000000063
```

Output:

```
28
999999938
1000000018000000080
```

## License

MIT, see `LICENSE`.
