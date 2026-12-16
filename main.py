import os
from math import gcd, isqrt, prod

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
    # Bases 2, 7, 61 decide every n < 2**32; the seven Sinclair bases
    # decide every n < 2**64.
    for a in (2, 7, 61) if n < 4294967296 else BASES:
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


def rho(n, c=1):
    """One nontrivial factor of composite n, Pollard-Brent."""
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
                g = gcd(q, n)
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


def pack_state(moduli, residues):
    """CRT-pack residues into one integer modulo the product."""
    x = residues[0]
    m = moduli[0]
    for mi, ri in zip(moduli[1:], residues[1:]):
        t = ((ri - x) * pow(m, -1, mi)) % mi
        x += m * t
        m *= mi
    return x, m


def backtrack(n, x, ys, c, step):
    g = 1
    y = ys
    for _ in range(step + 1):
        y = (y * y + c) % n
        g = gcd(x - y, n)
        if g > 1:
            return g
    return g


def batch_rho(moduli):
    """Split every modulus; Brent lanes CRT-packed into one big integer.

    One mulmod on the packed state advances every lane at once in C.
    When a lane splits it leaves the pack and the rest repack smaller.
    Returns a list of nontrivial factors, one per modulus.
    """
    lanes = list(range(len(moduli)))
    found = {}
    yv = {i: 2 for i in lanes}
    xv = {i: 2 for i in lanes}
    r = 1
    phase = 0  # 0 = advance r steps, 1 = search r steps against anchor
    left = r
    c = 1
    while lanes:
        ms = [moduli[i] for i in lanes]
        Y, N = pack_state(ms, [yv[i] for i in lanes])
        X, _ = pack_state(ms, [xv[i] for i in lanes])
        repack = False
        while left > 0:
            step = 256 if left > 256 else left
            YS = Y
            if phase == 0:
                i = 0
                while i + 4 <= step:
                    Y = (Y * Y + c) % N
                    Y = (Y * Y + c) % N
                    Y = (Y * Y + c) % N
                    Y = (Y * Y + c) % N
                    i += 4
                while i < step:
                    Y = (Y * Y + c) % N
                    i += 1
            else:
                q = 1
                i = 0
                while i + 4 <= step:
                    Y = (Y * Y + c) % N
                    d1 = X - Y
                    Y = (Y * Y + c) % N
                    d2 = X - Y
                    Y = (Y * Y + c) % N
                    d3 = X - Y
                    Y = (Y * Y + c) % N
                    q = q * d1 * d2 * d3 * (X - Y) % N
                    i += 4
                while i < step:
                    Y = (Y * Y + c) % N
                    q = q * (X - Y) % N
                    i += 1
                if gcd(q, N) > 1:
                    for i in lanes:
                        yv[i] = Y % moduli[i]
                        xv[i] = X % moduli[i]
                    still = []
                    for i in lanes:
                        gi = gcd(q, moduli[i])
                        if gi == moduli[i]:
                            gi = backtrack(moduli[i], xv[i],
                                           YS % moduli[i], c, step)
                        if 1 < gi < moduli[i]:
                            found[i] = gi
                        elif gi == moduli[i]:
                            found[i] = rho(moduli[i], 2)
                        else:
                            still.append(i)
                    lanes = still
                    left -= step
                    repack = True
                    break
            left -= step
        if repack or not lanes:
            continue
        for i in lanes:
            yv[i] = Y % moduli[i]
        if phase == 0:
            phase = 1
            left = r
        else:
            phase = 0
            r <<= 1
            left = r
            for i in lanes:
                xv[i] = yv[i]
    return [found[i] for i in range(len(moduli))]


_PRIMORIAL_BIG = None


def primorial_big():
    """Product of all primes up to 24576, built once per run."""
    global _PRIMORIAL_BIG
    if _PRIMORIAL_BIG is None:
        bound = 24576
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 157):
            if sieve[i]:
                sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        primes = []
        i = sieve.find(1, 3)
        while i != -1:
            primes.append(i)
            i = sieve.find(1, i + 1)
        chunks = [prod(primes[i:i + 64])
                  for i in range(0, len(primes), 64)]
        while len(chunks) > 1:
            chunks = [chunks[i] * chunks[i + 1] if i + 1 < len(chunks)
                      else chunks[i] for i in range(0, len(chunks), 2)]
        _PRIMORIAL_BIG = 2 * chunks[0]
    return _PRIMORIAL_BIG


def batch_trial(mods):
    """gcd(mod, primorial) for every mod via one remainder tree.

    Bernstein batch smoothness: the big primorial is reduced modulo
    the product tree of the moduli, so every modulus gets its gcd
    against all primes up to 24576 for a handful of C-level big-int
    divisions instead of thousands of Python trial divisions.
    """
    levels = [mods]
    while len(levels[-1]) > 1:
        cur = levels[-1]
        levels.append([cur[i] * cur[i + 1] if i + 1 < len(cur) else cur[i]
                       for i in range(0, len(cur), 2)])
    rems = [primorial_big() % levels[-1][0]]
    for lvl in reversed(levels[:-1]):
        rems = [rems[i // 2] % lvl[i] for i in range(len(lvl))]
    return [gcd(m, z) for m, z in zip(mods, rems)]


def solve(nums):
    """Sigma for every number, hard composites factored in batches."""
    results = [1] * len(nums)
    factors = [dict() for _ in nums]
    # Work queue of (index, value, multiplicity) still to factor.
    queue = [(i, x, 1) for i, x in enumerate(nums)]
    while queue:
        hard = []
        for idx, n, mult in queue:
            out = factors[idx]
            while n > 1:
                g = gcd(n, PRIMORIAL)
                if g == 1:
                    break
                for p in SMALL:
                    if g % p == 0:
                        e = 0
                        while n % p == 0:
                            n //= p
                            e += 1
                        out[p] = out.get(p, 0) + e * mult
                        if n == 1:
                            break
            if n == 1:
                continue
            r = isqrt(n)
            if r * r == n:
                hard.append((idx, r, mult * 2, True))
            elif is_prime(n):
                out[n] = out.get(n, 0) + mult
            else:
                # Fermat probe: a product of two close primes splits
                # in a few integer square roots instead of a rho walk.
                split = 0
                a = r
                for _ in range(8):
                    a += 1
                    b2 = a * a - n
                    b = isqrt(b2)
                    if b * b == b2 and a > b:
                        split = a - b
                        break
                if split > 1:
                    queue.append((idx, split, mult))
                    queue.append((idx, n // split, mult))
                else:
                    hard.append((idx, n, mult, False))
        queue = []
        # Square roots re-enter the queue; true hard nodes batch-split.
        nodes = []
        for idx, n, mult, is_root in hard:
            if is_root:
                queue.append((idx, n, mult))
            else:
                nodes.append((idx, n, mult))
        if not nodes:
            continue
        # Dedupe identical moduli, then one batch trial division
        # against every prime up to 16384 splits the medium factors
        # before rho ever sees them.
        by_mod = {}
        for node in nodes:
            by_mod.setdefault(node[1], []).append(node)
        mods = sorted(by_mod, reverse=True)
        splits = {}
        if len(mods) >= 4:
            for m, g in zip(mods, batch_trial(mods)):
                if 1 < g < m:
                    splits[m] = g
        rest = [m for m in mods if m not in splits]
        # Greedy packs of at most six pairwise-coprime moduli, so the
        # CRT packing is valid; a shared factor would split both, so
        # conflicting moduli simply land in different packs.
        packs = []
        for m in rest:
            for pack in packs:
                if len(pack) < 6 and all(gcd(m, o) == 1 for o in pack):
                    pack.append(m)
                    break
            else:
                packs.append([m])
        for pack in packs:
            if len(pack) == 1:
                splits[pack[0]] = rho(pack[0])
            else:
                for m, d in zip(pack, batch_rho(pack)):
                    splits[m] = d
        for m, group in by_mod.items():
            d = splits[m]
            for idx, n, mult in group:
                queue.append((idx, d, mult))
                queue.append((idx, n // d, mult))
    for i, out in enumerate(factors):
        total = 1
        for p, e in out.items():
            if e == 1:
                total *= p + 1
            else:
                total *= (p ** (e + 1) - 1) // (p - 1)
        results[i] = total
    return results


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
    nums = [int(tok) for tok in data.split()[1:]]
    # Dedupe while preserving order.
    uniq = list(dict.fromkeys(nums))
    sig = dict(zip(uniq, solve(uniq)))
    text = "\n".join(str(sig[x]) for x in nums) + "\n"
    if name:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


main()
