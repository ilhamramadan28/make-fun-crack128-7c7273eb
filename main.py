import os
from math import gcd, isqrt

# Sieve primes below 1000 and pack them into chunk products (< 2^62) so
# trial division is a handful of C-implemented gcd calls per number.
def _chunks(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    chunks = []
    prod = 1
    group = []
    for p in range(2, limit):
        if sieve[p]:
            if prod > (1 << 62) // p:
                chunks.append((prod, group))
                prod = 1
                group = []
            prod *= p
            group.append(p)
    if group:
        chunks.append((prod, group))
    return chunks

CHUNKS = _chunks(1000)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    # Caller guarantees n is coprime to all primes below 1000 (or n is a
    # rho split of such a number), so no small-prime scan is needed.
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

def rho(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = c + 1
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
                # Reduce q only every 8 steps: the unreduced product
                # stays under ~560 bits and gcd(q, n) is unchanged.
                for i in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                    if i & 7 == 7:
                        q %= n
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
        c += 1

def factor(n, out):
    # Perfect powers first: rho is slow on prime squares/cubes.
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    c = round(n ** (1 / 3))
    while c * c * c > n:
        c -= 1
    while (c + 1) ** 3 <= n:
        c += 1
    if c * c * c == n and c > 1:
        factor(c, out)
        factor(c, out)
        factor(c, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)

def solve_one(n):
    out = []
    for prod, group in CHUNKS:
        if group[0] * group[0] > n:
            break
        if gcd(n, prod) > 1:
            for p in group:
                if p * p > n:
                    break
                while n % p == 0:
                    out.append(p)
                    n //= p
            if n == 1:
                break
    if n > 1:
        factor(n, out)
    out.sort()
    return " ".join(map(str, out))

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:1 + int(data[0])]))
    lines = [solve_one(n) for n in nums]
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, name[:-3] + ".out")
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    with os.fdopen(fd, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.chmod(path, 0o644)

if __name__ == "__main__":
    main()
