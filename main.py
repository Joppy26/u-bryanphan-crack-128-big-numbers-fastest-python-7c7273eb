"""Fastest Python factorer for make.fun.

Reads /input/<id>.in (or $MAKEFUN_INPUT_DIR) and writes /output/<id>.out
(or $MAKEFUN_OUTPUT_DIR).  Each input holds N then N integers below 2^62;
each output line holds that integer's prime factors in non-decreasing order.

Method, tuned for least CPU in pure Python:
  * one gcd against the primorial of the primes below 1000 decides whether
    any small factor exists at all (a single C-level gcd instead of 168
    Python trial divisions); when one does, four sub-primorial gcds say
    which quarters of the prime list to trial-divide, and the rest are
    skipped;
  * perfect-square / perfect-cube checks via isqrt / cbrt, so prime powers
    never reach Pollard's rho;
  * deterministic Miller-Rabin: bases 2, 7, 61 below 2^32, and the seven
    bases known to decide every integer below 2^64 above that;
  * Pollard's rho with Brent's cycle search, differences batched 256 at a
    time into one gcd, the batch product reduced modulo n only every four
    steps (unrolled), with a fixed start and polynomial so two runs write
    identical bytes;
  * one Pollard p-1 stage (bounds 1000, then 2000) once rho's budget shows
    the smallest factor is large: the exponentiation is a single built-in
    pow in C, and it splits a good share of hard semiprimes outright;
  * a cache, since the same X may appear more than once.
"""

import os
from math import cbrt, gcd, isqrt

# Primes below 1000 and their product (the primorial).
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
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p
del _p

# The same primes in four quarters, each with its own primorial, so small
# factors can be located with gcds before any trial division.
_GROUPS = []
for _i in range(0, len(_SMALL), 42):
    _chunk = _SMALL[_i:_i + 42]
    _prod = 1
    for _p in _chunk:
        _prod *= _p
    _GROUPS.append((_prod, _chunk))
del _i, _chunk, _prod, _p

# Miller-Rabin base sets, both proven deterministic in their range:
# 2, 7, 61 below 2^32; the seven-base set below 2^64.
_BASES_SMALL = (2, 7, 61)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for n < 2^64 (n odd, no factor below 1000,
    or a sub-factor of such a number, so n >= 1009 or n is a large prime
    power root; small cases are still handled)."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _BASES_SMALL if n < 4294967296 else _BASES_64:
        a %= n
        if a == 0:
            continue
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


_PM1 = None


def _pollard_pm1(n):
    """A proper factor of n by Pollard's p-1, or None.

    Stage bounds 1000 then 2000: a = 2^(lcm 1..1000) mod n, then raised to
    the ratio lcm(1..2000)/lcm(1..1000).  Each stage is one built-in pow.
    The exponents are built once, lazily, on first use.
    """
    global _PM1
    if _PM1 is None:
        sieve = bytearray(b"\x01") * 2001
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 55):
            if sieve[i]:
                sieve[i * i:2001:i] = b"\x00" * len(sieve[i * i:2001:i])
        e1000 = e2000 = 1
        for p in range(2, 2001):
            if not sieve[p]:
                continue
            q = p
            while q * p <= 2000:
                q *= p
            e2000 *= q
            if p <= 1000:
                q = p
                while q * p <= 1000:
                    q *= p
                e1000 *= q
        _PM1 = (e1000, e2000 // e1000)
    e1000, ratio = _PM1
    a = pow(2, e1000, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        return None
    a = pow(a, ratio, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    return None


def _rho(n):
    """A proper factor of composite n, by Pollard's rho with Brent's
    cycle search.  Fixed start/polynomial sequence: deterministic."""
    c = 1
    pm1_done = False
    while True:
        y = 2
        g = 1
        r = 1
        x = ys = 0
        while g == 1:
            if r == 2048 and not pm1_done and n > 281474976710656:
                # Rho has spent its cheap budget without splitting n, so
                # the smallest factor is probably large: try p-1 once,
                # then resume rho where it left off if that fails.
                pm1_done = True
                d = _pollard_pm1(n)
                if d is not None:
                    return d
            x = y
            # Advance r steps (cheap: no difference product).
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                cnt = r - k
                if cnt > 256:
                    cnt = 256
                k += cnt
                q = 1
                # Compare cnt steps against x, batching the differences;
                # reduce the product modulo n only every four steps.
                for _ in range(cnt >> 2):
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    q = q * d % n
                for _ in range(cnt & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
            r <<= 1
        if g == n:
            # The batch caught both factors: walk it again one step at a
            # time to isolate one of them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Polynomial failed on this n; retry with the next one.
        c += 1


def _factor(n):
    """Prime factors of n in non-decreasing order."""
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # Some prime below 1000 divides n.  g is the product of the distinct
        # such primes; a quarter of the list needs trial division only when
        # its primorial shares a factor with g.
        for prod, chunk in _GROUPS:
            if gcd(g, prod) == 1:
                continue
            for p in chunk:
                if p * p > n:
                    break
                while n % p == 0:
                    out.append(p)
                    n //= p
            if n == 1:
                return out
        if n < 1018081:
            # Every prime factor below 1000 is out, and a composite leftover
            # would need two factors of at least 1009: this one is prime.
            out.append(n)
            out.sort()
            return out
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1018081:
            # No prime factor below 1000 (see above), so m is prime.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        # Prime cubes reach rho only slowly relative to a cube-root check;
        # float cbrt is exact enough to nominate the root, verified here.
        r = int(cbrt(m) + 0.5)
        for cand in (r - 1, r, r + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.append(cand)
                stack.append(cand)
                stack.append(cand)
                break
        else:
            d = _rho(m)
            stack.append(d)
            stack.append(m // d)
    out.sort()
    return out


# It works because cheap gcd and primality screens dispose of easy cases, leaving only hard composites for deterministic Pollard rho to split recursively.
def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        # Local sample check only: the graders mount /input and close
        # standard input, so this path never runs there.
        import sys

        data = sys.stdin.buffer.read()
        name = None
    tokens = data.split()
    if not tokens:
        return
    count = int(tokens[0])
    cache = {}
    lines = []
    for tok in tokens[1:1 + count]:
        n = int(tok)
        line = cache.get(n)
        if line is None:
            line = " ".join(map(str, _factor(n)))
            cache[n] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if name is None:
        import sys

        sys.stdout.write(text)
    else:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
