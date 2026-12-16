"""Factor up to 128 integers below 2**62, fastest in pure Python.

Method (standard optimal algorithm first, then micro-optimisation):
  1. One C-implemented gcd against the primorial of all primes < 1000
     replaces trial division: gcd == 1 skips the whole small-factor scan
     (the common case for prime-heavy inputs), and when gcd > 1 the small
     factors are exactly the prime divisors of that gcd, which is factored
     by trial division with an early stop at sqrt(remaining gcd).
  2. Perfect-square check via math.isqrt (C speed) before anything costly,
     so squares of large primes never reach Pollard's rho.
  3. Deterministic Miller-Rabin for < 2**64 (the 7-base set
     2, 325, 9375, 28178, 450775, 9780504, 1795265022), with cheaper
     proven base sets for smaller ranges.  No pseudoprime below 2**64
     passes.
  4. Cube check on known composites, then Pollard-Brent rho with batched
     gcd (128 steps per gcd), tight local-variable loop, deterministic
     parameters (same input -> same bytes on every run), backtracking when
     the batched gcd overshoots to n, and a fresh polynomial on failure.
  5. Duplicate inputs are served from a cache; input is parsed from raw
     bytes and the whole answer is written in a single write.

Contract: read the only file in /input/<id>.in, write /output/<id>.out.
When no /input file exists (sample checks), fall back to stdin -> stdout.
"""

import os
import sys
from math import gcd, isqrt

# --- primes below 1000 and their primorial, built once at startup ---------
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b"\x00" * len(range(_i * _i, 1000, _i))
_PRIMES = tuple(_i for _i in range(2, 1000) if _sieve[_i])
del _sieve, _i

_PRIMORIAL = 1
for _p in _PRIMES:
    _PRIMORIAL *= _p
del _p

# Deterministic Miller-Rabin base sets, cheapest first by range.
#   n < 9,080,191                 -> bases 31, 73
#   n < 4,759,123,141             -> bases 2, 7, 61
#   n < 2,152,302,898,747         -> bases 2, 3, 5, 7, 11
#   otherwise (< 2**64)           -> the 7-base set below
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for n < 2**64.

    Caller guarantees n > 1 and n has no prime factor below 1000, so any
    n < 1009**2 is prime outright.
    """
    if n < 1018081:  # 1009**2, smallest product of two primes >= 1009
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
    d >>= s
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES_BIG
    nm1 = n - 1
    # Every base is below its tier's lower bound (largest base overall is
    # 1795265022 < 2152302898747), so no a %= n reduction is ever needed.
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard(n):
    """Return a non-trivial factor of composite n (Pollard-Brent).

    Deterministic: start value and polynomial constant depend only on the
    attempt counter, never on randomness, so repeated runs agree byte for
    byte.  The gcd is batched over 128 steps; if a batch overshoots to n
    we backtrack step by step, and if that also yields n we retry with the
    next polynomial.
    """
    c = 1
    while True:
        y = c + 1
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor_rest(n, out):
    """Append prime factors of n to out.

    n > 1 and n has no prime factor below 1000; the same holds for every
    divisor pushed on the stack, which is what _is_prime relies on.
    """
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        # m is composite and not a square: a cube root, if any, is far
        # cheaper than rho steps against a ~2**20 prime factor.  Below
        # 1009**3 a cube would need a root with a prime factor < 1000,
        # which m does not have, so the check is skipped there.
        approx = round(m ** (1.0 / 3.0)) if m >= 1027243729 else 0
        for t in (approx - 2, approx - 1, approx, approx + 1, approx + 2):
            if t > 1 and t * t * t == m:
                stack.append(t)
                stack.append(t)
                stack.append(t)
                break
        else:
            d = _pollard(m)
            stack.append(d)
            stack.append(m // d)


def _factor_line(x):
    """Sorted prime factors of x as one space-separated line."""
    n = x
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # The small prime factors of n are exactly the prime divisors of
        # g.  Factor g (not n) by trial division, stopping as soon as the
        # remainder is 1 or provably prime.
        rest = g
        for p in _PRIMES:
            if p * p > rest:
                break
            if rest % p == 0:
                rest //= p
                while n % p == 0:
                    n //= p
                    out.append(p)
                if rest == 1:
                    break
        if rest > 1:
            # rest is prime: any composite remainder would have had a
            # factor <= sqrt(rest), which the loop above would have found.
            while n % rest == 0:
                n //= rest
                out.append(rest)
    if n > 1:
        _factor_rest(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    names = []
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out_path = "/output/" + name[:-3] + ".out"
    else:
        data = sys.stdin.buffer.read()
        out_path = None

    ints = list(map(int, data.split()))
    if not ints:
        return
    count = ints[0]
    cache = {}
    lines = []
    append = lines.append
    for x in ints[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = _factor_line(x)
            cache[x] = line
        append(line)
    payload = ("\n".join(lines) + "\n").encode()
    if out_path is None:
        sys.stdout.buffer.write(payload)
    else:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "wb") as fh:
            fh.write(payload)


if __name__ == "__main__":
    main()
