"""Divisor Sum Sprint: sigma(X) for up to 128 integers X < 2**62.

Strategy, tuned for CPU time:
  * Strip prime factors <= 997 with one C-level gcd against their
    primorial instead of 168 Python trial divisions.
  * Perfect squares are reduced to their root (exponents doubled),
    which avoids Pollard rho on the many square inputs.
  * Primality by the deterministic 7-base Miller-Rabin set that is
    exact below 2**64, so strong pseudoprimes are never misjudged.
  * Remaining composites are factored by Pollard's rho with Brent's
    cycle search run simultaneously modulo the product of a chunk of
    them: one shared polynomial sequence finds a factor of each, so
    several hard semiprimes cost little more than one.  A number the
    shared sequence fails on falls back to individual rho runs with
    different constants.
  * sigma is the exact product of (p**(e+1) - 1) // (p - 1).
"""

import os
from math import gcd, isqrt

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
# Product of PRIMES.
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696

# Deterministic Miller-Rabin bases for n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in BASES:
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


def pollard_one(n, c, y):
    """One Brent-rho run; a nontrivial factor of n, or None on failure."""
    c %= n
    if c < 3:
        c += 3
    y %= n
    r = 1
    while r <= 1 << 20:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r:
            ys = y
            q = 1
            m = 128 if r - k > 128 else r - k
            for _ in range(m):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g != 1:
                if g == n:
                    while True:
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                        if g > 1:
                            return g if g < n else None
                return g
            k += 128
        r <<= 1
    return None


def batch_factors(nums):
    """A nontrivial factor of each composite in nums (None on failure).

    One Brent-rho sequence modulo the product of the chunk: modulo any
    prime factor p of any entry it is the same sequence an individual
    run would follow, and a batched gcd of the differences against the
    product reveals whichever entries have collided modulo a factor.
    Entries drop out as they are factored, shrinking the modulus.
    """
    factors = [None] * len(nums)
    remaining = list(range(len(nums)))
    modulus = 1
    for i in remaining:
        modulus *= nums[i]
    c = 1234567
    y = 12345 % modulus
    r = 1
    while remaining and r <= 1 << 19:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and remaining:
            ys = y
            q = 1
            m = 128 if r - k > 128 else r - k
            for _ in range(m):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            if g != 1:
                still = []
                for i in remaining:
                    gi = gcd(g, nums[i])
                    if gi == 1:
                        still.append(i)
                    elif gi < nums[i]:
                        factors[i] = gi
                    else:
                        # Both factors may sit in q; replay this batch
                        # modulo nums[i] to isolate the first hit.  A hit
                        # of nums[i] itself is a polynomial failure for
                        # this entry: leave its factor None for fallback.
                        yy = ys % nums[i]
                        xx = x % nums[i]
                        for _ in range(m):
                            yy = (yy * yy + c) % nums[i]
                            gg = gcd(xx - yy, nums[i])
                            if gg > 1:
                                if gg < nums[i]:
                                    factors[i] = gg
                                break
                remaining = still
                if remaining:
                    modulus = 1
                    for i in remaining:
                        modulus *= nums[i]
                    y %= modulus
                    x %= modulus
            k += 128
        r <<= 1
    return factors


def split_into(value, mult, exps, pool):
    """Record prime factors of value; queue composites into pool."""
    stack = [(value, mult)]
    while stack:
        v, mu = stack.pop()
        if v == 1:
            continue
        root = isqrt(v)
        if root * root == v:
            stack.append((root, mu * 2))
        elif is_prime(v):
            exps[v] = exps.get(v, 0) + mu
        else:
            pool.append([v, mu, exps])


def sigma_all(values):
    """sigma(x) for each distinct x, as a dict."""
    exps_by_x = {}
    pool = []
    for x in values:
        if x in exps_by_x:
            continue
        exps = {}
        exps_by_x[x] = exps
        m = x
        g = gcd(m, PRIMORIAL)
        if g > 1:
            for p in PRIMES:
                if g == 1 or m == 1:
                    break
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    exps[p] = e
                    g //= p
        if m > 1:
            split_into(m, 1, exps, pool)
    while pool:
        # Largest first: hard semiprimes sit near the top of the range
        # and share a chunk, so one sequence factors several of them.
        pool.sort(key=lambda entry: entry[0], reverse=True)
        next_pool = []
        for start in range(0, len(pool), 10):
            chunk = pool[start:start + 10]
            factors = batch_factors([entry[0] for entry in chunk])
            for entry, f in zip(chunk, factors):
                v, mu, exps = entry
                if f is None:
                    for c, y0 in ((987654321, 6789), (555555557, 999),
                                  (123456789, 424242), (2718281828, 31415),
                                  (1618033988, 27182), (1414213562, 17320)):
                        f = pollard_one(v, c, y0)
                        if f is not None:
                            break
                # f is a nontrivial factor; both halves go back through
                # the square/primality split, composites to the next pool.
                split_into(f, mu, exps, next_pool)
                split_into(v // f, mu, exps, next_pool)
        pool = next_pool
    result = {}
    for x, exps in exps_by_x.items():
        s = 1
        for p, e in exps.items():
            s *= (pow(p, e + 1) - 1) // (p - 1)
        result[x] = s
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(name for name in os.listdir(in_dir)
                   if name.endswith(".in"))
    if not names:
        names = sorted(os.listdir(in_dir))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    values = list(map(int, data[1:1 + int(data[0])])) if data else []
    sigmas = sigma_all(values)
    text = "".join("%d\n" % sigmas[x] for x in values)
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs(out_dir, exist_ok=True)
    tmp_path = os.path.join(out_dir, stem + ".out.tmp")
    with open(tmp_path, "w") as fh:
        fh.write(text)
    os.chmod(tmp_path, 0o644)
    os.replace(tmp_path, os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
