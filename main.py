#!/usr/bin/env python3
"""Exact divisor sums sigma(n) for up to 128 values of n below 2^62.

Strategy, cheapest test first:
  * strip small prime factors (primes under 1000) using one gcd per
    primorial chunk instead of one modulo per prime;
  * recognise primes with the deterministic 7-base Miller-Rabin set
    that is exact below 2^64;
  * split perfect squares and cubes through integer roots;
  * crack whatever composite remains with Pollard's rho in Brent's
    cycle form, batching the gcd over blocks of steps.
Repeated inputs are answered from a cache.  Input is the single file
in /input (first token = count); answers go to /output/<id>.out.
"""
import os
from math import gcd, isqrt


def _sieve(limit):
    flags = bytearray(b"\x01") * limit
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            step = i
            start = i * i
            flags[start::step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i, f in enumerate(flags) if f]


# (chunk product, primes in chunk); products stay under 2^62 so the
# gcd against a residue is a single fast C call.
_CHUNKS = []
_acc, _bucket = 1, []
for _p in _sieve(1000):
    if _acc * _p >= (1 << 62):
        _CHUNKS.append((_acc, _bucket))
        _acc, _bucket = 1, []
    _acc *= _p
    _bucket.append(_p)
if _bucket:
    _CHUNKS.append((_acc, _bucket))

_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    odd = n - 1
    twos = (odd & -odd).bit_length() - 1
    odd >>= twos
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, odd, n)
        if x in (1, n - 1):
            continue
        for _ in range(twos - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho_factor(n):
    """A nontrivial divisor of composite n (Brent's rho variant)."""
    if n % 2 == 0:
        return 2
    const = 1
    while True:
        y = n % 1000003 + 2 + const
        block = 256
        g = span = prod = 1
        anchor = saved = 0
        while g == 1:
            anchor = y
            for _ in range(span):
                y = (y * y + const) % n
            done = 0
            while done < span and g == 1:
                saved = y
                take = min(block, span - done)
                for _ in range(take):
                    y = (y * y + const) % n
                    prod = prod * (anchor - y) % n
                g = gcd(prod, n)
                done += block
            span <<= 1
        if g == n:  # overshot: replay the last block step by step
            g = 1
            while g == 1:
                saved = (saved * saved + const) % n
                g = gcd(anchor - saved, n)
        if g != n:
            return g
        const += 1  # degenerate cycle; try another polynomial


def _collect(n, bag):
    """Append the prime factors of n, with multiplicity, to bag."""
    if n == 1:
        return
    if _is_prime(n):
        bag.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        _collect(root, bag)
        _collect(root, bag)
        return
    guess = round(n ** (1.0 / 3.0))
    for cand in (guess - 1, guess, guess + 1):
        if cand > 1 and cand ** 3 == n:
            for _ in range(3):
                _collect(cand, bag)
            return
    cut = _rho_factor(n)
    _collect(cut, bag)
    _collect(n // cut, bag)


def _sigma_from_factors(factors):
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        term = 1
        power = 1
        while i < len(factors) and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def sigma(n):
    """Sum of all positive divisors of n (sigma(1) = 1 by convention)."""
    if n == 1:
        return 1
    answer = 1
    rest = n
    for product, primes in _CHUNKS:
        if rest == 1:
            break
        if gcd(rest, product) == 1:
            continue
        for p in primes:
            if rest % p:
                continue
            term = 1
            power = 1
            while rest % p == 0:
                rest //= p
                power *= p
                term += power
            answer *= term
            if rest == 1:
                break
    if rest > 1:
        bag = []
        _collect(rest, bag)
        answer *= _sigma_from_factors(bag)
    return answer


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    seen = {}
    out_lines = []
    for tok in tokens[1:1 + count]:
        value = int(tok)
        if value not in seen:
            seen[value] = sigma(value)
        out_lines.append(str(seen[value]))
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as fh:
        fh.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
