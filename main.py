"""Fastest exact prime factorization for up to 128 integers below 2**62.

Strategy, tuned by benchmarking against a reference-style implementation
(trial division by primes below 1000, 7-base Miller-Rabin, Pollard-Brent
with a gcd every 128 steps) and a Floyd-rho variant:

* Small factors (primes <= 997) are stripped with one gcd against their
  primorial product, computed in C; the factors present are then located
  with gcds against 16-prime chunk products instead of 168 trial
  divisions in Python.
* A leftover below 997**2 with no small factor is prime outright.
* Perfect squares are caught with isqrt, perfect cubes (after a failed
  primality test) with a float cube root verified in integers.
* Primality is deterministic Miller-Rabin: tiered small prime bases
  below the smallest strong pseudoprime to those bases, and the known
  seven bases that decide every n < 2**64 above that.
* Remaining composites are split with Pollard's rho / Brent cycle search.
  The advance phase is unrolled and skips the modular reduction on every
  second step (the unreduced value is congruent mod n).  In the search
  phase the gcd batch product q is accumulated without reduction for
  blocks of 8 steps and reduced once per block, which roughly halves
  the search-step cost versus reducing q at every step.
* Duplicate inputs are answered from a cache.  Everything is
  deterministic: fixed starting point and polynomial, incremented only
  on the rare restart path.
"""

import os
from math import gcd, isqrt

# Product of all primes <= 997, and the same primes in chunks of 16 with
# each chunk's product, for locating small factors via gcd.
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
CHUNKS = (
    (0x1c443f2f861d29c3a, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)),
    (0xcbadfa429cce372785e4e53da7, (59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131)),
    (0x8667de4dc3a6791d5260ea82afd883, (137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223)),
    (0x18fff02e26261079121f13b5d127efec9, (227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311)),
    (0xfb3a2e2b7a912ba638bcd1ad63e3cf6ad1, (313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409)),
    (0x2b36d26a9127100a6890fc77c9925f85d953, (419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503)),
    (0x50b7f3ca2087c69c20ac11fbf32ef6e4e1153, (509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613)),
    (0x3efcd084e667c855f19eb5c6c8ea119a7b2189, (617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719)),
    (0x307f14315d45758412383e07ae6cf15b045d01d, (727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827)),
    (0x18d9c0f87c89b6c258071aa0760b134a7883db05, (829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941)),
    (0xaa45e363633ab2c42083, (947, 953, 967, 971, 977, 983, 991, 997)),
)


def is_prime(n):
    """Deterministic for n < 2**64; n has no prime factor <= 997 here."""
    if n >= 341550071728321:
        # Seven bases known to decide every n < 2**64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    elif n >= 3474749660383:
        bases = (2, 3, 5, 7, 11, 13, 17)
    elif n >= 2152302898747:
        bases = (2, 3, 5, 7, 11, 13)
    elif n >= 3215031751:
        bases = (2, 3, 5, 7, 11)
    elif n >= 25326001:
        bases = (2, 3, 5, 7)
    elif n >= 1373653:
        bases = (2, 3, 5)
    else:
        bases = (2, 3)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    y = 2
    c = 1
    while True:
        r = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            adv = r
            while adv >= 8:
                y = y * y + c
                y = (y * y + c) % n
                y = y * y + c
                y = (y * y + c) % n
                y = y * y + c
                y = (y * y + c) % n
                y = y * y + c
                y = (y * y + c) % n
                adv -= 8
            while adv:
                y = (y * y + c) % n
                adv -= 1
            k = 0
            while k < r:
                ys = y
                take = r - k
                if take > 128:
                    take = 128
                q = 1
                left = take
                while left >= 8:
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                    left -= 8
                while left:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    left -= 1
                g = gcd(q, n)
                k += take
                if g > 1:
                    break
            r <<= 1
        if g == n:
            # Both factors landed in one batch: redo it step by step.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        y += 1
        c += 1


def factor(n, out):
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for chunk_prod, chunk_primes in CHUNKS:
            if g == 1:
                break
            cg = gcd(g, chunk_prod)
            if cg == 1:
                continue
            if cg in chunk_primes:
                p = cg
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                continue
            for p in chunk_primes:
                if cg % p == 0:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    g //= p
                    if g == 1:
                        break
        if n == 1:
            return
    if n < 994009:  # 997**2: no small factor left, so n is prime
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        tmp = []
        factor(r, tmp)
        out.extend(tmp)
        out.extend(tmp)
        return
    if is_prime(n):
        out.append(n)
        return
    if n > 1000000000:
        r = round(n ** 0.3333333333333333)
        for cand in (r - 1, r, r + 1):
            if cand * cand * cand == n:
                tmp = []
                factor(cand, tmp)
                out.extend(tmp)
                out.extend(tmp)
                out.extend(tmp)
                return
    d = pollard_brent(n)
    factor(d, out)
    factor(n // d, out)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    cache = {}
    lines = []
    for token in data[1:]:
        x = int(token)
        line = cache.get(x)
        if line is None:
            out = []
            factor(x, out)
            out.sort()
            line = " ".join(map(str, out))
            cache[x] = line
        lines.append(line)
    out_name = name.rsplit(".", 1)[0] + ".out" if "." in name else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")


main()
