import os
import sys
from math import gcd, isqrt

# Odd primes up to 1000 (2 is stripped by bit tricks), grouped into chunks
# whose product stays below 2**62 so one gcd can clear a whole chunk.
def _chunks():
    n = 1000
    b = bytearray(b"\x01") * (n + 1)
    b[0] = b[1] = 0
    i = 2
    while i * i <= n:
        if b[i]:
            b[i * i:n + 1:i] = bytes((n - i * i) // i + 1)
        i += 1
    primes = [i for i in range(3, n + 1, 2) if b[i]]
    out = []
    prod = 1
    cur = []
    for p in primes:
        if prod * p >= (1 << 62):
            out.append((prod, cur))
            prod = p
            cur = [p]
        else:
            prod *= p
            cur.append(p)
    out.append((prod, cur))
    return out


_CHUNKS = _chunks()
_BASES_SMALL = (2, 7, 61)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_FERMAT_MAX = 1024
_RHO_BATCH = 128
_RHO_QMOD = 8
_RHO_RCAP = 131072


def _is_prime(n):
    # Deterministic Miller-Rabin; caller guarantees n is odd, > 1, and
    # coprime to every prime <= 1000 (trial division ran first).
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in (_BASES_SMALL if n < 4294967296 else _BASES_64):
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


def _fermat(n):
    # Bounded Fermat search: instant when the two factors sit close to
    # sqrt(n); gives up after _FERMAT_MAX steps so rho takes over.
    a = isqrt(n) + 1
    for _ in range(_FERMAT_MAX):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            f = a - b
            return f if f > 1 else 0
        a += 1
    return 0


def _rho(n):
    # Pollard rho with Brent cycle search and batched gcd. Each attempt
    # starts at y = 2 with c drawn from a 64-bit LCG seeded by n, so every
    # run walks the same path; an attempt that runs past _RHO_RCAP rounds
    # restarts with the next c, which cuts the long tail of unlucky cycles.
    # The batch product is reduced mod n every _RHO_QMOD steps instead of
    # every step, which measured faster on 62-bit inputs.
    state = (n * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
    m = _RHO_BATCH
    qmod = _RHO_QMOD
    while True:
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        y = 2
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        c = (state >> 11) % (n - 1) + 1
        g = 1
        r = 1
        x = y
        ys = y
        while g == 1 and r <= _RHO_RCAP:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > m:
                    lim = m
                while lim >= qmod:
                    for _ in range(qmod):
                        y = (y * y + c) % n
                        q = q * (x - y)
                    q %= n
                    lim -= qmod
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g


def _icbrt(n):
    # Exact integer cube root by Newton iteration from a bit-length seed;
    # the caller verifies r*r*r == n, so no float ever decides anything.
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x * x * x > n:
        x -= 1
    while (x + 1) * (x + 1) * (x + 1) <= n:
        x += 1
    return x


def _factor(n, out):
    if n % 2 == 0:
        t = (n & -n).bit_length() - 1
        out.extend([2] * t)
        n >>= t
        if n == 1:
            return
    for prod, chunk in _CHUNKS:
        p0 = chunk[0]
        if p0 * p0 > n:
            out.append(n)
            return
        if gcd(n, prod) == 1:
            continue
        for p in chunk:
            if p * p > n:
                out.append(n)
                return
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    if n == 1:
        return
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(v):
            out.append(v)
            continue
        r = _icbrt(v)
        if r * r * r == v:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        d = _fermat(v)
        if not d:
            d = _rho(v)
        stack.append(d)
        stack.append(v // d)


def _solve(data):
    nums = data.split()
    if not nums:
        return b""
    count = int(nums[0])
    vals = nums[1:1 + count]
    cache = {}
    lines = []
    for tok in vals:
        line = cache.get(tok)
        if line is None:
            facs = []
            _factor(int(tok), facs)
            facs.sort()
            line = " ".join(map(str, facs))
            cache[tok] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def _main():
    argv = sys.argv
    if len(argv) > 1:
        with open(argv[1], "rb") as fh:
            data = fh.read()
        out = _solve(data)
        if len(argv) > 2:
            with open(argv[2], "wb") as fh:
                fh.write(out)
        else:
            sys.stdout.buffer.write(out)
        return
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or os.environ.get("INPUT_DIR") or "/input"
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or os.environ.get("OUTPUT_DIR") or "/output"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(_solve(data))
        return
    data = sys.stdin.buffer.read()
    sys.stdout.buffer.write(_solve(data))


_main()
