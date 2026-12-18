# Fermat window + p-1 probe before Brent rho sigma

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/linjiangyu52-coder/divisor-sum-sprint-p490/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/linjiangyu52-coder/divisor-sum-sprint-p490/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
competition on make.fun.

`main.py` (Python 3.13, standard library only) reads N and then N integers
X below 2^62 from the `.in` file in `$MAKEFUN_INPUT_DIR` (fallback
`/input`) and writes sigma(X) — the sum of all positive divisors of X —
one per line to the matching `.out` file.

How it factors, fastest split first:

- prime factors up to 47 are stripped with a single gcd against their
  product;
- primality is deterministic Miller-Rabin (bases 2, 7, 61 below 2^32;
  Sinclair's seven bases below 2^64), so strong pseudoprimes and
  Carmichael numbers are still split;
- a large composite first gets the splits Pollard's rho is blind to: a
  perfect-square check, a short Fermat window for close prime factors,
  and a Pollard p-1 probe with exponent lcm(1..128) — one C-implemented
  `pow()` that catches smooth p-1 factors;
- whatever remains is split by Pollard's rho in Brent's form with batched
  gcd and deterministic pseudo-random polynomials seeded from n itself,
  restarting on a fresh polynomial if a cycle closes without a factor.

Sigma is then the product of (p^(e+1) - 1) / (p - 1) over the
factorisation, in exact integer arithmetic, and repeated inputs are
answered from a cache.

Verified against all four public examples in the competition kit, against
brute-force divisor sums for every X from 2 to 2999, and against
constructed factorisations (semiprimes and multi-prime products with
prime factors from 12 to 31 bits).
