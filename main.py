"""Crack 128 Big Numbers: fastest Python factorer (X < 2**62, N <= 128).

Angle (per-number, no cross-number batch GCD):
  1. Cache duplicate inputs.
  2. Peel every prime factor <= 1000 with ONE gcd against the primorial
     (product of the 168 primes <= 1000, hex literal below).  The gcd
     reveals each distinct small prime once; each is then divided out
     with its full multiplicity.  A remainder <= 10**6 is then prime
     automatically (a composite would have a factor <= 1000).
  3. Perfect-square check (isqrt) and perfect-cube check (float cube
     root, corrected with exact integer arithmetic) so prime powers
     never reach rho.
  4. Deterministic Miller-Rabin, tiered by size (see _is_prime).
  5. Brent's Pollard rho with the gcd batched inside the iteration:
     products of differences are accumulated and reduced mod n every
     4 steps, one gcd per 256 steps.  If a batch gcd comes back as n,
     backtrack through that batch; if that also yields n (or an attempt
     runs implausibly long), restart deterministically with the next
     polynomial constant / seed.

Everything is deterministic: fixed seeds, no randomness, no clock.
Stdlib only.  The grader reads /input/<id>.in and writes
/output/<id>.out; if there is no such input file, fall back to
stdin -> stdout (the public sample format).
"""

import sys
from math import gcd, isqrt
from os import listdir, makedirs

# Primes <= 1000 (168 of them), used to extract the distinct small
# factors revealed by the primorial gcd.
_PRIMES = (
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

# Product of _PRIMES (1380 bits), as a hex literal so startup pays no
# sieve/multiplication cost.  bench.py verifies it equals prod(_PRIMES).
# Bound 1000 was chosen by measurement: one gcd costs ~4 us locally,
# versus ~30 us for bound 10000 (whose extraction then also gets dear),
# while rho needs only ~40 iterations for a factor near 1000 anyway.
_PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2**62 (in fact < 2**64).

    Tiered known results, so small remainders pay for fewer bases:
      n < 4_759_123_141        -> bases 2, 7, 61
      n < 2_152_302_898_747    -> bases 2, 3, 5, 7, 11
      n < 2**64                -> bases 2, 325, 9375, 28178, 450775,
                                  9780504, 1795265022 (Sinclair's set)
    The pseudoprime traps (smallest strong pseudoprimes to small base
    sets, Carmichael numbers) are all caught: no tier ever tests a
    base set below its proven threshold.  Callers guarantee n > 10**6
    and n has no prime factor <= 1000, so n is odd and every base is
    coprime to n; the a >= n guard only matters for the 2,7,61 tier
    if this is ever reused on tiny inputs.
    """
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _rho(n):
    """Return a nontrivial factor of composite n via Brent's rho.

    Batch size 256 steps per gcd; the difference product q is reduced
    mod n every 4 steps (measured faster than every step, and than
    every 8).  The advance phase is unrolled by 4.  Deterministic
    restarts: attempt t uses polynomial x*x + (1+t) from seed 2+t.
    """
    attempt = 0
    while True:
        c = 1 + attempt
        y = 2 + attempt
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= 1 << 20:
            x = y
            if r >= 4:
                for _ in range(r // 4):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if 256 < r - k else r - k
                main = lim // 4 * 4
                for _ in range(lim // 4):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim - main):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
            r *= 2
        if g == n:
            # The batch contained factors of both sides (or q hit 0):
            # replay it one step at a time to isolate one factor.
            for _ in range(256):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
        # g == n even after backtracking, or the attempt ran past the
        # r cap: restart with the next deterministic polynomial/seed.
        attempt += 1


def _factor_rest(n, out):
    """Append the prime factors of n to out (unsorted).

    Invariant: n > 1 and n has no prime factor <= 1000.  It is kept by
    every recursive call (roots and rho factors divide n).
    """
    while True:
        if n <= 1000000:
            # Composite would need a factor <= sqrt(n) <= 1000.
            out.append(n)
            return
        root = isqrt(n)
        if root * root == n:
            sub = []
            _factor_rest(root, sub)
            out.extend(sub)
            out.extend(sub)
            return
        if n > 1000000000:
            # Perfect cube?  Cube root > 1000 here, so a cube was not
            # already peeled.  Float estimate, exact correction.
            t = round(n ** (1 / 3))
            while (t + 1) ** 3 <= n:
                t += 1
            while t ** 3 > n:
                t -= 1
            if t ** 3 == n:
                sub = []
                _factor_rest(t, sub)
                out.extend(sub)
                out.extend(sub)
                out.extend(sub)
                return
        if _is_prime(n):
            out.append(n)
            return
        d = _rho(n)
        _factor_rest(d, out)
        n //= d


def _factor_line(n, cache):
    """Factor one input value; return its output line (cached)."""
    line = cache.get(n)
    if line is not None:
        return line
    original = n
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # Extract each distinct prime <= 1000 dividing n from g, then
        # divide it out of n with full multiplicity.  One gcd is
        # enough: any small prime dividing n also divides g.
        gg = g
        for p in _PRIMES:
            if p * p > gg:
                break
            if gg % p == 0:
                if p == 2:
                    tz = (n & -n).bit_length() - 1
                    out.extend([2] * tz)
                    n >>= tz
                else:
                    while True:
                        quot, rem = divmod(n, p)
                        if rem:
                            break
                        n = quot
                        out.append(p)
                while gg % p == 0:
                    gg //= p
                if gg == 1:
                    break
        if gg > 1:
            # Remaining gg is prime (its factors are <= 1000 and any
            # composite remainder would have shown a factor <= sqrt).
            p = gg
            if p == 2:
                tz = (n & -n).bit_length() - 1
                out.extend([2] * tz)
                n >>= tz
            else:
                while True:
                    quot, rem = divmod(n, p)
                    if rem:
                        break
                    n = quot
                    out.append(p)
    if n > 1:
        _factor_rest(n, out)
        out.sort()
    line = " ".join(map(str, out))
    cache[original] = line
    return line


def _solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    cache = {}
    lines = [_factor_line(x, cache) for x in nums[1:1 + nums[0]]]
    if not lines:
        return b""
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        makedirs("/output", exist_ok=True)
        for name in sorted(names):
            with open("/input/" + name, "rb") as f:
                data = f.read()
            with open("/output/" + name[:-3] + ".out", "wb") as f:
                f.write(_solve(data))
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.buffer.write(_solve(data))


if __name__ == "__main__":
    main()
