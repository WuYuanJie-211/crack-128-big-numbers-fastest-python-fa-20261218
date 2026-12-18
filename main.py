import os
import sys
from math import gcd, isqrt

# Odd primes below 100 (2 is stripped by bit tricks). Trial division only
# goes this far: past 100 the Brent rho below finds a leftover factor of
# size p in about sqrt(p) steps, which measured cheaper than testing
# every prime up to 1000 on numbers that have no small factor at all.
_SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97)
_BASES_SMALL = (2, 7, 61)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_FERMAT_MAX = 16


def _is_prime(n):
    # Deterministic Miller-Rabin; caller guarantees n is odd, > 1, and
    # coprime to every prime below 100 (trial division ran first).
    # Bases (2, 7, 61) decide every n < 2**32; the seven-base set
    # decides every n < 2**64, so strong pseudoprimes and Carmichael
    # numbers in range are all caught.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in (_BASES_SMALL if n < 4294967296 else _BASES_64):
        if a >= n:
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
    # run walks the same path. An attempt whose round length r passes
    # 32768 restarts with the next c: for the largest factor in range
    # (near 2**31) a collision is expected after roughly 60000 steps,
    # so the cap cuts unlucky tails at about three times that.
    # The batch product q is reduced mod n only every 8 steps (the
    # block is unrolled), which measured about 20% faster than reducing
    # every step on 62-bit inputs; the r-advance phase is unrolled by 4.
    state = (n * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
    gcdl = gcd
    while True:
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        c = (state >> 11) % (n - 1) + 1
        y = 2
        g = 1
        r = 1
        x = y
        ys = y
        while g == 1 and r <= 32768:
            x = y
            rr = r
            while rr >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 4
            while rr:
                y = (y * y + c) % n
                rr -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > 128:
                    lim = 128
                while lim >= 8:
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y) % n
                    lim -= 8
                while lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    lim -= 1
                g = gcdl(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcdl(x - ys, n)
        if 1 < g < n:
            return g


def _factor(n, out):
    if n % 2 == 0:
        t = (n & -n).bit_length() - 1
        out.extend([2] * t)
        n >>= t
        if n == 1:
            return
    # Trial-divide by the primes below 100. divmod does the divisibility
    # test and the division in one step; the p*p break proves primality
    # for whatever is left once p passes sqrt(n) (strict >, so a leftover
    # square of a small prime still gets split).
    for p in _SMALL:
        if p * p > n:
            out.append(n)
            return
        q, r = divmod(n, p)
        while r == 0:
            out.append(p)
            n = q
            if n == 1:
                return
            q, r = divmod(n, p)
    # Miller-Rabin before any deeper work: on a prime this ends the job
    # without touching rho, and on a composite it costs one powmod.
    if _is_prime(n):
        out.append(n)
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
        # No cube-root check: rho splits p**3 in about sqrt(p) steps,
        # far cheaper than a Newton cube root on every composite.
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
    # Pin the output file mode to 0644 whatever umask we inherit.
    os.umask(0o022)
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
