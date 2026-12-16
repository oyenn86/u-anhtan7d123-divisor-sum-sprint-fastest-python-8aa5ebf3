"""Sum of divisors sigma(X) for up to 128 integers X < 2^62, as fast as possible.

Reads the single file in /input, writes the matching file in /output.
Falls back to stdin/stdout when /input is absent (local testing only).

Method: deterministic Miller-Rabin for < 2^64 (the proven 7-base set),
small-prime stripping for composites, perfect-square shortcut, and
Pollard-Brent factorisation with batched gcd. Deterministic throughout:
the Pollard constant walks 1, 2, 3, ... on failure, never random.
"""

import os
import sys
from math import gcd, isqrt

# Primes up to 1000.
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Bases that decide primality for every n < 2^64 (Jaeschke / Sorenson-Webster).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64. Caller handles small factors."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """One nontrivial factor of composite n. Deterministic constant walk."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Batch overshot: replay the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this constant closes without a factor; try the next


def _factor(n, out):
    """Append prime factors of n (with multiplicity) to out. n >= 2."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor(r, out)
        _factor(r, out)
        return
    d = _pollard_brent(n)
    _factor(d, out)
    _factor(n // d, out)


def sigma(x):
    if x < 2:
        return x  # sigma(1) = 1; 0 is outside the input range, kept total
    if is_prime(x):
        return x + 1
    # Composite: peel small primes first (smooth numbers, prime powers,
    # small factor times a large prime all finish here or nearly so).
    factors = {}
    n = x
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            factors[p] = e
            if n == 1:
                break
    if n > 1:
        if is_prime(n):
            # Common finish (small factor times a large prime): record the
            # prime directly instead of routing through _factor, which would
            # repeat this primality test and an isqrt before appending it.
            factors[n] = factors.get(n, 0) + 1
        else:
            rest = []
            _factor(n, rest)
            for p in rest:
                factors[p] = factors.get(p, 0) + 1
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = "/input"
    name = None
    data = None
    if os.path.isdir(in_dir):
        names = os.listdir(in_dir)
        if names:
            name = names[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    xs = nums[1:1 + nums[0]] if nums else []
    cache = {}
    lines = []
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    text = "\n".join(lines) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
