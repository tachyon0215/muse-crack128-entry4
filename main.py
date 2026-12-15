"""Crack 128: fast prime factorization for integers up to 2**62 - 1.

Reads the single case file in /input (first line N, then N integers),
writes one line per integer to /output/<id>.out with its prime factors
in non-decreasing order, repeated with multiplicity, space separated.

Pipeline per integer:
  1. strip small factors in bulk with a primorial gcd, then by trial
     division over the small primes themselves;
  2. deterministic Miller-Rabin for 64-bit integers;
  3. perfect-power detection (integer k-th roots), recursing on the root;
  4. one bounded Pollard p-1 shot;
  5. Pollard-Brent rho with batched gcd for the remaining composites.
All parameter choices are fixed sequences, so the run is deterministic.
Standard library only.
"""

import os
import sys
from math import gcd, isqrt


# ---------------------------------------------------------------- primes

def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if flags[i]]


_SMALL_PRIMES = _sieve(1000)
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p


def _strip_small(n, out):
    """Remove every prime factor below 1000 from n, appending to out."""
    if n == 1:
        return n
    g = gcd(n, _PRIMORIAL)
    if g == 1:
        return n
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        if g % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    return n


# ------------------------------------------------------- primality test

# This base set is deterministic for every n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


# -------------------------------------------------------- perfect powers

def _iroot(n, k):
    """Floor of the k-th root of n, from a float seed plus correction."""
    if n < 2:
        return n
    x = int(round(n ** (1.0 / k)))
    if x < 1:
        x = 1
    while pow(x, k) > n:
        x -= 1
    while pow(x + 1, k) <= n:
        x += 1
    return x


def _perfect_power(n):
    """Return (root, k) with n == root**k and k maximal, else None."""
    top = n.bit_length() - 1
    for k in range(top, 1, -1):
        r = _iroot(n, k)
        if r > 1 and pow(r, k) == n:
            return r, k
    return None


# ------------------------------------------------------------- Pollard p-1

def _pollard_p1(n):
    """One stage-1 Pollard p-1 shot with bound 1000; factor or None."""
    a = 2
    for p in _SMALL_PRIMES:
        pe = p
        while pe * p <= 1000:
            pe *= p
        a = pow(a, pe, n)
        if a == 1:
            return None
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    return None


# ---------------------------------------------------------- Pollard-Brent

def _brent(n, y0, c):
    """One Brent rho attempt with parameters (y0, c); factor or None."""
    y = y0 % n
    c = c % n
    m = 128
    g = 1
    r = 1
    ys = y
    x = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = (q * abs(x - y)) % n
            g = gcd(q, n)
            k += m
        r <<= 1
        if r > (1 << 22):
            return None
    if g == n:
        # The batched product collapsed; walk the last block one by one.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
        if g == n:
            return None
    return g


def _rho(n):
    """Split a composite n into a non-trivial factor, deterministically."""
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        attempt += 1
        d = _brent(n, 1 + attempt, attempt)
        if d is not None and 1 < d < n:
            return d


# -------------------------------------------------------------- driver

def _factor_into(n, out):
    if n == 1:
        return
    n = _strip_small(n, out)
    if n == 1:
        return
    if _is_prime(n):
        out.append(n)
        return
    pp = _perfect_power(n)
    if pp is not None:
        root, k = pp
        sub = []
        _factor_into(root, sub)
        for f in sub:
            out.extend([f] * k)
        return
    d = _pollard_p1(n)
    if d is None:
        d = _rho(n)
    _factor_into(d, out)
    _factor_into(n // d, out)


_CACHE = {}


def factor(n):
    hit = _CACHE.get(n)
    if hit is not None:
        return hit
    out = []
    _factor_into(n, out)
    out.sort()
    _CACHE[n] = out
    return out


def main():
    in_dir = "/input"
    out_dir = "/output"
    names = [nm for nm in os.listdir(in_dir) if nm.endswith(".in")]
    names.sort()
    if not names:
        return
    name = names[0]
    with open(os.path.join(in_dir, name), "r") as fh:
        data = fh.read().split()
    if not data:
        return
    count = int(data[0])
    values = [int(tok) for tok in data[1 : 1 + count]]
    lines = [" ".join(map(str, factor(x))) for x in values]
    os.makedirs(out_dir, exist_ok=True)
    target = os.path.join(out_dir, name[:-3] + ".out")
    with open(target, "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    sys.exit(main())
