#!/usr/bin/env python3
"""Exact prime factorisation of up to 128 integers below 2**62.

Pipeline, cheapest test first:
  1. Trial-divide by every prime up to 1000 (this also completely
     factors smooth inputs and proves small remainders prime).
  2. Deterministic Miller-Rabin for integers below 2**64, using the
     well-known seven-base set of Jim Sinclair, with the C-implemented
     three-argument pow() doing the modular exponentiation.
  3. An integer-square-root test, so prime squares split instantly.
  4. The remaining hard composites are split in groups of five by a
     CRT-packed Pollard-Brent rho: one big-integer iteration modulo
     the product of the group advances the rho sequence modulo every
     member at once, and a batched gcd reveals whichever member
     shares a factor.  Solved members drop out and the modulus
     shrinks.  After a short rho warm-up (which catches small
     factors), a staged Pollard p-1 pass runs on the survivors --
     exponentiating by lcm(1..3000) in chunks with the C pow(), and
     checking the gcd after each chunk so a factor is caught as soon
     as its p-1 becomes smooth -- before rho resumes where it left
     off.  A plain single-number rho is the fallback for any member
     whose packed attempt degenerates.
Duplicate inputs are factored once.
"""

import os
import sys
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return tuple(i for i in range(2, limit + 1) if sieve[i])


_SMALL_PRIMES = _primes_upto(1000)

# Deterministic Miller-Rabin bases for every integer below 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_PM1_CHUNKS = None


def _pm1_chunks():
    """Exponent chunks whose product is lcm(1..3000).

    Each chunk is a product of prime powers p**e <= 3000, kept below
    about 384 bits so the staged gcd checks are frequent.
    """
    global _PM1_CHUNKS
    if _PM1_CHUNKS is None:
        chunks = []
        cur = 1
        for p in _primes_upto(3000):
            q = p
            while q * p <= 3000:
                q *= p
            cur *= q
            if cur.bit_length() > 384:
                chunks.append(cur)
                cur = 1
        if cur > 1:
            chunks.append(cur)
        _PM1_CHUNKS = chunks
    return _PM1_CHUNKS


def _is_prime(n):
    """Deterministic primality test.

    The caller guarantees n is odd, greater than 37, and has no prime
    factor at most 1000 (small factors are stripped before this is
    called, and every factor produced later inherits that property),
    so no small-prime prescreen is needed here.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho_single(n, c):
    """Return a non-trivial factor of the odd composite n.

    Brent's variant of Pollard's rho with batched gcd (one gcd per
    64 steps); the polynomial constant increases if an attempt
    degenerates.
    """
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 64:
                    lim = 64
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += lim
            r <<= 1
            if r > 1 << 24:
                break
        if g == n:
            # Both factors landed in one batch: replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def _pm1_stage(ns, remaining, out):
    """Staged Pollard p-1 on the packed group; return unsolved indices.

    Members split by p-1 are recorded in out.  A member whose whole
    value divides a-1 at some stage is exhausted for p-1 (both of
    its prime factors turned smooth at once) and is handed back for
    rho, as are members p-1 never touches.
    """
    active = list(remaining)
    exhausted = []
    modulus = 1
    for i in active:
        modulus *= ns[i]
    a = 2
    for chunk in _pm1_chunks():
        if not active:
            break
        a = pow(a, chunk, modulus)
        g = gcd(a - 1, modulus)
        if g > 1:
            drop = []
            for i in active:
                n = ns[i]
                gi = gcd(g, n)
                if 1 < gi < n:
                    out[i] = gi
                    drop.append(i)
                elif gi == n:
                    exhausted.append(i)
                    drop.append(i)
            if drop:
                dropped = set(drop)
                active = [i for i in active if i not in dropped]
                if active:
                    modulus = 1
                    for i in active:
                        modulus *= ns[i]
                    a %= modulus
    return active + exhausted


def _split_group(ns):
    """Return one non-trivial factor for each composite in ns.

    CRT-packed Brent rho modulo the product of the group: the packed
    sequence reduced modulo any member is that member's own rho
    sequence, so one iteration advances every member.  After the
    block size passes 256 a staged p-1 pass runs on the survivors,
    then rho resumes with its block size and position intact.
    """
    out = [0] * len(ns)
    remaining = list(range(len(ns)))
    modulus = 1
    for n in ns:
        modulus *= n
    c = 1
    y = 2
    r = 1
    q = 1
    pm1_done = False
    while remaining:
        if not pm1_done and r > 256:
            pm1_done = True
            remaining = _pm1_stage(ns, remaining, out)
            if not remaining:
                break
            modulus = 1
            for i in remaining:
                modulus *= ns[i]
            y %= modulus
            q = 1
            continue
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and remaining:
            ys = y
            lim = r - k
            if lim > 64:
                lim = 64
            for _ in range(lim):
                y = (y * y + c) % modulus
                q = (q * (x - y)) % modulus
            g = gcd(q, modulus)
            k += lim
            if g > 1:
                solved = []
                for i in remaining:
                    n = ns[i]
                    gi = gcd(g, n)
                    if 1 < gi < n:
                        out[i] = gi
                        solved.append(i)
                    elif gi == n:
                        # Replay this batch modulo n alone.
                        xi = x % n
                        ysi = ys % n
                        gg = 1
                        while gg == 1:
                            ysi = (ysi * ysi + c) % n
                            gg = gcd(xi - ysi, n)
                        if 1 < gg < n:
                            out[i] = gg
                        else:
                            out[i] = _rho_single(n, 2)
                        solved.append(i)
                if solved:
                    done = set(solved)
                    remaining = [i for i in remaining if i not in done]
                    if not remaining:
                        break
                    modulus = 1
                    for i in remaining:
                        modulus *= ns[i]
                    y %= modulus
                    x %= modulus
                    q = 1
                else:
                    q = 1
        r <<= 1
        if r > 1 << 22 and remaining:
            for i in remaining:
                out[i] = _rho_single(ns[i], 2)
            break
    return out


def _factor_all(values):
    """Map each distinct input value to its sorted prime factors."""
    factors = {v: [] for v in values}
    classify = []
    for v in values:
        n = v
        out = factors[v]
        for p in _SMALL_PRIMES:
            if p * p > n:
                if n > 1:
                    out.append(n)
                n = 1
                break
            if n % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    break
        if n > 1:
            classify.append((n, v))
    while classify:
        pending = []
        while classify:
            m, owner = classify.pop()
            if m == 1:
                continue
            if _is_prime(m):
                factors[owner].append(m)
                continue
            root = isqrt(m)
            if root * root == m:
                classify.append((root, owner))
                classify.append((root, owner))
                continue
            pending.append((m, owner))
        if not pending:
            break
        # Largest first, so similarly hard composites pack together.
        pending.sort(key=lambda item: item[0], reverse=True)
        for start in range(0, len(pending), 5):
            group = pending[start:start + 5]
            splits = _split_group([m for m, _ in group])
            for (m, owner), d in zip(group, splits):
                classify.append((d, owner))
                classify.append((m // d, owner))
    for v in values:
        factors[v].sort()
    return factors


def _solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    values = nums[1:1 + nums[0]]
    factors = _factor_all(list(dict.fromkeys(values)))
    lines = [" ".join(map(str, factors[v])) for v in values]
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is None:
        # Local-testing fallback: stdin in, stdout out.
        sys.stdout.write(_solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        result = _solve(fh.read())
    os.makedirs("/output", exist_ok=True)
    out_path = os.path.join("/output", name[:-3] + ".out")
    with open(out_path, "w") as fh:
        fh.write(result)
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


if __name__ == "__main__":
    main()
