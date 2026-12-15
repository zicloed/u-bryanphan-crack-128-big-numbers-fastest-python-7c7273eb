"""Factor up to 128 integers below 2^62 into primes, fast.

Reads the single case file in /input and writes /output/<id>.out with one
line per input number: its prime factors in non-decreasing order, each
repeated as often as it divides the number, separated by single spaces.

Method: one gcd against the product of the primes below 1000 to find
which small primes divide the number (none, for a prime or a product of
two large primes), square and cube
shortcuts, a deterministic Miller-Rabin test for numbers below 2^64
(the seven bases 2, 325, 9375, 28178, 450775, 9780504, 1795265022),
and Pollard's rho with Brent's cycle search and a batched gcd for the
composite leftovers. Everything is deterministic: the same input always
produces the same output bytes.
"""

from math import gcd, isqrt, prod
from os import listdir


def _small_primes(limit=1000):
    sieve = bytearray(limit)
    for i in range(2, isqrt(limit) + 1):
        if not sieve[i]:
            step = i
            start = i * i
            sieve[start:limit:step] = b"\x01" * len(range(start, limit, step))
    return [i for i in range(2, limit) if not sieve[i]]


SMALL = _small_primes()
PRIMORIAL = prod(SMALL)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor < 1000)."""
    d = n - 1
    s = ((d & -d).bit_length()) - 1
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
    """Return a nontrivial factor of composite n (Brent's rho)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                full = lim // 4 * 4
                for _ in range(0, full, 4):
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    q = q * d % n
                for _ in range(lim - full):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_line(x):
    """The answer line for one input number."""
    factors = []
    n = x
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                while n % p == 0:
                    factors.append(p)
                    n //= p
                if n == 1:
                    break
    if n > 1:
        stack = [n]
        while stack:
            m = stack.pop()
            r = isqrt(m)
            if r * r == m:
                stack.append(r)
                stack.append(r)
                continue
            r = round(m ** (1.0 / 3.0))
            while (r + 1) * (r + 1) * (r + 1) <= m:
                r += 1
            while r * r * r > m:
                r -= 1
            if r * r * r == m:
                stack.append(r)
                stack.append(r)
                stack.append(r)
                continue
            if is_prime(m):
                factors.append(m)
                continue
            d = rho(m)
            stack.append(d)
            stack.append(m // d)
    factors.sort()
    return " ".join(map(str, factors))


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out = solve(data)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(out)
    else:
        # Local sample check from the bounty brief: stdin in, stdout out.
        import sys

        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
