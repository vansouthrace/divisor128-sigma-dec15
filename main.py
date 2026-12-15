import os
from math import gcd, isqrt, prod
from random import Random

# Small primes by sieve, for cheap trial division.
def _primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i, v in enumerate(sieve) if v]

SMALL = _primes()
# Deterministic Miller-Rabin bases, valid for all n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    """Miller-Rabin; caller guarantees no prime factor <= 1000."""
    if n < 2:
        return False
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

def rho(n, salt=0):
    """Pollard-Brent on one composite n; return a nontrivial factor."""
    rng = Random(n ^ 0x9E3779B97F4A7C15 ^ (salt * 0x2545F4914F6CDD1D))
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n - 2)
        g, r = 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys, q = y, 1
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:  # batch overshot: replay last block step by step
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Polynomial/start failed; retry with fresh ones.

def _replay(n, x, ys, c, steps):
    y = ys
    for _ in range(steps):
        y = (y * y + c) % n
        g = gcd(x - y, n)
        if g == n:
            return None
        if g > 1:
            return g
    return None

def split_all(ns):
    """One nontrivial factor per composite in ns.

    All sequences run packed into a single residue modulo prod(ns)
    via CRT, so one big-int step in C advances every number at once.
    """
    if len(ns) == 1:
        return [rho(ns[0])]
    if len(ns) > 8:
        # Packed step cost grows quadratically in total bits, so pack
        # at most 8 at a time; largest (hardest) together, so easy
        # groups are not held up by one hard member's step count.
        order = sorted(range(len(ns)), key=lambda i: -ns[i])
        result = [None] * len(ns)
        for s in range(0, len(order), 8):
            group = order[s:s + 8]
            for i, f in zip(group, split_all([ns[i] for i in group])):
                result[i] = f
        return result
    result = [None] * len(ns)
    active = list(range(len(ns)))
    ys, cs, xs = {}, {}, {}
    for i in active:
        rng = Random(ns[i] ^ 0x9E3779B97F4A7C15)
        ys[i] = xs[i] = rng.randrange(1, ns[i])
        cs[i] = rng.randrange(1, ns[i] - 2)

    def build():
        big = prod(ns[i] for i in active)
        coeffs = []
        for i in active:
            part = big // ns[i]
            coeffs.append(part * pow(part, -1, ns[i]))  # needs coprime
        packed = [sum(state[i] * cf for i, cf in zip(active, coeffs)) % big
                  for state in (ys, cs, xs)]
        return big, packed[0], packed[1], packed[2]

    # Residuals sharing a factor cannot be CRT-packed; that shared
    # factor is itself a split. Extract those, pack the rest.
    while active:
        try:
            big, y, c, x = build()
            break
        except ValueError:
            total = prod(ns[i] for i in active)
            rest = []
            for i in active:
                g = gcd(ns[i], total // ns[i])
                if 1 < g < ns[i]:
                    result[i] = g
                else:
                    rest.append(i)
            if len(rest) == len(active):  # no progress: go individual
                for i in active:
                    result[i] = rho(ns[i], 2)
                return result
            active = rest
            if len(active) == 1:
                result[active[0]] = rho(ns[active[0]], 2)
                return result
    r = 1
    while active:
        x = y
        for _ in range(r):
            y = (y * y + c) % big
        k = 0
        while k < r and active:
            ys_block, q = y, 1
            steps = min(256, r - k)
            for _ in range(steps):
                y = (y * y + c) % big
                q = q * (x - y) % big
            hits = [(i, gcd(q, ns[i])) for i in active]
            hits = [(i, g) for i, g in hits if g > 1]
            if hits:
                done = {i for i, _ in hits}
                for i, g in hits:
                    if g < ns[i]:
                        result[i] = g
                    else:  # overshoot: isolate within the block
                        f = _replay(ns[i], x % ns[i], ys_block % ns[i],
                                    cs[i], steps)
                        result[i] = f if f else rho(ns[i], 1)
                active = [i for i in active if i not in done]
                if active:  # repack survivors, phase (r, k) preserved
                    for i in active:
                        ys[i], xs[i] = y % ns[i], x % ns[i]
                    big, y, c, x = build()
            k += steps
        r <<= 1
        if r > 1 << 22:  # should not happen; finish individually
            for i in active:
                result[i] = rho(ns[i], 3)
            break
    return result

def sigmas(values):
    """sigma(x) for each distinct x, factoring all inputs together."""
    facs, work = {}, []
    for x in values:
        fac, n = {}, x
        for p in SMALL:
            if p * p > n:
                break
            while n % p == 0:
                fac[p] = fac.get(p, 0) + 1
                n //= p
        facs[x] = fac
        if n > 1:
            work.append((x, n))
    while work:
        composites, nxt = [], []
        for x, n in work:
            root = isqrt(n)
            if root * root == n:  # prime squares / perfect powers
                nxt += [(x, root), (x, root)]
            elif is_prime(n):
                facs[x][n] = facs[x].get(n, 0) + 1
            else:
                composites.append((x, n))
        if composites:
            factors = split_all([n for _, n in composites])
            for (x, n), d in zip(composites, factors):
                nxt += [(x, d), (x, n // d)]
        work = nxt
    out = {}
    for x, fac in facs.items():
        total = 1
        for p, e in fac.items():
            total *= (pow(p, e + 1) - 1) // (p - 1)
        out[x] = total
    return out

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    name = next((f for f in names if f.endswith(".in")), names[0])
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    values = nums[1:1 + nums[0]]
    found = sigmas(set(values))  # duplicates factored only once
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(str(found[x]) for x in values) + "\n")

if __name__ == "__main__":
    main()
