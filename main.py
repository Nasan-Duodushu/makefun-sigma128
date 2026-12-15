# Sigma128: sum of positive divisors for up to 128 integers below 2^62.
# Strategy: strip small primes with one primorial gcd, decide primality
# with deterministic Miller-Rabin for 64-bit inputs, split stubborn
# composites with Brent's Pollard rho (restarting on a fresh constant
# whenever a cycle closes without a factor), then multiply the
# geometric series of each prime power. Results are cached, so a
# repeated input costs one dictionary lookup.
from math import gcd, isqrt
from os import environ, listdir, makedirs
from os.path import isdir, join
import sys

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p


def is_prime(n):
    """Deterministic Miller-Rabin, exact for every n below 2^64."""
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 1373653:
        bases = (2, 3)
    elif n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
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
    """One nontrivial factor of composite n, via Brent's rho.

    Deterministic: start 2, constants 1, 2, 3, ... in order, so two
    runs on the same input always walk the same path. A constant whose
    cycle closes on the whole modulus is abandoned for the next one.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            steps = 0
            while g == 1 and steps < 100000:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1


def factor(n, fac):
    """Add the prime factorisation of n into dict fac (prime -> exp)."""
    if n == 1:
        return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = fac.get(p, 0) + e
                if n == 1:
                    return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, fac)
        factor(r, fac)
        return
    d = rho(n)
    factor(d, fac)
    factor(n // d, fac)


CACHE = {}


def sigma(x):
    got = CACHE.get(x)
    if got is not None:
        return got
    fac = {}
    factor(x, fac)
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    CACHE[x] = total
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    return "\n".join(str(sigma(x)) for x in nums[1:1 + nums[0]]) + "\n"


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in listdir(in_dir) if f.endswith(".in")] \
        if isdir(in_dir) else []
    if names:
        name = names[0]
        with open(join(in_dir, name), "rb") as fh:
            answer = solve(fh.read())
        makedirs(out_dir, exist_ok=True)
        with open(join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(answer)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
