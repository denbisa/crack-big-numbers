import os
import sys
from math import gcd, isqrt, prod

# Sieve primes up to 8000 at import (bytearray slice assignment is
# C-speed). Trial division to 5000 by one primorial gcd; chunk gcds
# only run to identify factors when that gcd actually hits.
def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(2, limit + 1) if sieve[i]]


PRIMES = _primes_upto(8000)
TRIAL = [p for p in PRIMES if p <= 5000]
PRIMORIAL = prod(TRIAL)
# Chunks of 128 trial primes: (primorial of chunk, primes in chunk).
CHUNKS = [(prod(TRIAL[i:i + 128]), TRIAL[i:i + 128])
          for i in range(0, len(TRIAL), 128)]

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Pollard p-1 stage 1+2 parameters. E = lcm(1..500); stage 2 primes
# in (500, 6000] walked by prime gaps. pow() runs in C, so stage 1 is
# cheap, and stage 2 catches a factor p when p-1 is 500-smooth times
# one prime <= 6000 -- a sizable slice of hard semiprimes that rho
# would otherwise spend thousands of Python iterations on.
_E = 1
for _p in PRIMES:
    if _p > 500:
        break
    _q = _p
    while _q * _p <= 500:
        _q *= _p
    _E *= _q
_STAGE2 = [p for p in PRIMES if 500 < p <= 7000]
_GAPS = [_STAGE2[i + 1] - _STAGE2[i] for i in range(len(_STAGE2) - 1)]


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def p_minus_1(n):
    """Return a nontrivial factor of n, or None."""
    x = pow(2, _E, n)
    g = gcd(x - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        return None
    y = pow(x, _STAGE2[0], n)
    gap_pow = {}
    qprod = y - 1
    cnt = 1
    for d in _GAPS:
        gp = gap_pow.get(d)
        if gp is None:
            gp = gap_pow[d] = pow(x, d, n)
        y = y * gp % n
        qprod = qprod * (y - 1) % n
        cnt += 1
        if cnt >= 256:
            g = gcd(qprod, n)
            if 1 < g < n:
                return g
            if g == n:
                return None
            qprod = 1
            cnt = 0
    if cnt:
        g = gcd(qprod, n)
        if 1 < g < n:
            return g
    return None


def rho(n):
    """Pollard-Brent: return a nontrivial factor of composite n."""
    seed = n ^ 0x9E3779B97F4A7C15
    while True:
        # Deterministic pseudo-random start/polynomial per attempt, so
        # output never depends on system randomness.
        seed = (seed * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        y = seed % n
        seed = (seed * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        c = seed % (n - 1) + 1
        m = 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                # Unrolled by 8 with one modular reduction of q per
                # group: measurably faster than reducing every step.
                while lim >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    lim -= 8
                while lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    lim -= 1
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Unlucky polynomial: retry with the next seed.


def factor(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for primorial, primes in CHUNKS:
            if gcd(g, primorial) > 1:
                for p in primes:
                    if g % p == 0:
                        while n % p == 0:
                            out.append(p)
                            n //= p
                        if n == 1:
                            return
    if n < 5000 * 5000:
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    # p-1 stage 1+2 first: C-speed pow plus a short gap walk beats
    # rho on the slice of hard factors with smooth p-1. Only worth it
    # when rho would be long, i.e. n is large; small n goes straight
    # to rho.
    d = p_minus_1(n) if n > 1 << 40 else None
    if d is None:
        d = rho(n)
    factor(d, out)
    factor(n // d, out)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            fac = []
            factor(x, fac)
            fac.sort()
            line = " ".join(map(str, fac))
            cache[x] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if not names:
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            result = solve(fh.read())
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(result)


if __name__ == "__main__":
    main()
