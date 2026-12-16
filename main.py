import os
from math import gcd, isqrt

# Product of the primes up to 47: one C-level gcd strips every small
# factor at once instead of a Python trial-division loop.
PRIMORIAL = 614889782588491410
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
# Deterministic Miller-Rabin bases for every n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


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


def rho(n):
    """One nontrivial factor of composite n, Pollard-Brent."""
    if n % 2 == 0:
        return 2
    c = 1
    gd = gcd
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                step = r - k
                if step > 256:
                    step = 256
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Add the prime factorisation of n into dict out."""
    while True:
        g = gcd(n, PRIMORIAL)
        if g == 1:
            break
        for p in SMALL:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if n == 1:
                    return
        if n == 1:
            return
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    out = {}
    factor(n, out)
    total = 1
    for p, e in out.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
        name = None
    nums = data.split()
    cache = {}
    lines = []
    for tok in nums[1:]:
        x = int(tok)
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    text = "\n".join(lines) + "\n"
    if name:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


main()
