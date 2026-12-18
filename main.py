#!/usr/bin/env python3
"""Divisor Sum Sprint entry: Fermat window + p-1 probe before Brent rho.

Reads N then N integers X (2 <= X < 2**62) from the single .in file in
$MAKEFUN_INPUT_DIR (fallback /input) and writes sigma(X), the sum of all
positive divisors, one per line to the matching .out file in
$MAKEFUN_OUTPUT_DIR (fallback /output).  With no input directory present
it falls back to stdin/stdout for local testing.

Pipeline per number:
  1. strip prime factors up to 47 with a single gcd against their product;
  2. prove primality with deterministic Miller-Rabin (bases 2, 7, 61 below
     2**32; Sinclair's seven bases below 2**64);
  3. for a large composite, first try the cheap splits that rho is blind
     to: a perfect square (isqrt), a short Fermat window for close prime
     factors, and a Pollard p-1 probe whose exponent is lcm(1..128), which
     is a single C-implemented pow() and catches smooth p-1 factors;
  4. split whatever remains with Pollard's rho in Brent's form, batched
     gcd, deterministic pseudo-random polynomials seeded from n itself,
     restarting on a fresh polynomial if a cycle closes without a factor
     or runs implausibly long.
Sigma is the product of (p**(e+1) - 1) // (p - 1) over the factorisation.
Repeated inputs are answered from a cache.
"""

import os
import sys
from math import gcd, isqrt, lcm

SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
SMALL_SET = frozenset(SMALL_PRIMES)
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin base sets.
BASES_SMALL = (2, 7, 61)  # exact below 2**32
BASES_LARGE = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # < 2**64

# Pollard p-1 probe exponent: every integer up to 128 divides it, so a
# prime factor p with p - 1 128-smooth (with multiplicity) divides
# 2**P_MINUS_1_EXP - 1.
P_MINUS_1_EXP = lcm(*range(1, 129))

FERMAT_STEPS = 160
PROBE_MIN_BITS = 44  # probes only pay off when rho would be slow


def is_prime(n):
    """Deterministic primality for n < 2**62."""
    if n < 50:
        return n in SMALL_SET
    if n % 2 == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = BASES_SMALL if n < (1 << 32) else BASES_LARGE
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def fermat_window(n):
    """Split n if its factors are close; return a factor or None."""
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    for _ in range(FERMAT_STEPS):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def p_minus_1_probe(n):
    """Split n if some prime factor p has smooth p - 1; else None."""
    exp = P_MINUS_1_EXP
    while exp > 1:
        g = gcd(pow(2, exp, n) - 1, n)
        if g == 1:
            return None
        if g < n:
            return g
        # Both factors caught at once: halve the exponent and retry,
        # which often separates them.
        exp //= 2
    return None


def pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    seed = n ^ 0x9E3779B97F4A7C15
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        y = seed % n
        c = (seed >> 17) % (n - 1) + 1
        if c == n - 2:  # x^2 - 2 degenerates
            c = 1
        m = 128
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = m if m < r - k else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    # A zero difference must stay in the product: it is
                    # how a cycle that closes modulo all of n at once is
                    # detected (q becomes 0, gcd(0, n) == n, and the
                    # replay below then forces a fresh polynomial).
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > (1 << 21):
                # Far past the expected rho length for a factor below
                # 2**31; this polynomial is unlucky, draw another.
                g = n
                break
        if g == n:
            # The batch overshot (or timed out): replay it step by step
            # to isolate a single factor if there is one.
            g = 1
            steps = 0
            while g == 1 and steps <= m:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
            if g == 1 or g == n:
                continue
        return g


def factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    if n.bit_length() > PROBE_MIN_BITS:
        d = fermat_window(n)
        if d is None:
            d = p_minus_1_probe(n)
    else:
        root = isqrt(n)
        d = root if root * root == n else None
    if d is None:
        d = pollard_brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def sigma(x):
    """Sum of all positive divisors of x."""
    n = x
    factors = []
    if gcd(n, PRIMORIAL) > 1:
        for p in SMALL_PRIMES:
            while n % p == 0:
                factors.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        factor_into(n, factors)
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        power = p
        term = 1 + p
        i += 1
        while i < len(factors) and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    cache = {}
    lines = []
    for v in values:
        ans = cache.get(v)
        if ans is None:
            ans = sigma(v)
            cache[v] = ans
        lines.append(str(ans))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    if os.path.isdir(in_dir):
        names = sorted(name for name in os.listdir(in_dir)
                       if name.endswith(".in"))
        if names:
            os.makedirs(out_dir, exist_ok=True)
            for name in names:
                with open(os.path.join(in_dir, name), "rb") as fh:
                    result = solve(fh.read())
                with open(os.path.join(out_dir, name[:-3] + ".out"),
                          "w") as fh:
                    fh.write(result)
            return
    sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
