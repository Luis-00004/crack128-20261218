"""Local verification + benchmarks for main.py (not used by the grader).

Run:  python3 bench.py
Checks correctness against trial division / an independent Miller-Rabin
(first 12 prime bases), then times categories mirroring the hidden
tests.  All generation uses a fixed seed, so runs are reproducible.
"""

import builtins
import math
import os
import random
import subprocess
import sys
import tempfile
import time

import main

MAX_X = 4611686018427387903  # 2**62 - 1
rng = random.Random(20261218)


def is_prime_independent(n):
    """Miller-Rabin with the first 12 prime bases (valid < 2**64)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def check_line(x, line):
    fac = list(map(int, line.split()))
    assert fac == sorted(fac), (x, line)
    assert math.prod(fac) == x, (x, line)
    assert all(is_prime_independent(p) for p in fac), (x, line)
    return fac


def solve(xs):
    data = ("\n".join([str(len(xs))] + list(map(str, xs))) + "\n").encode()
    return main._solve(data).decode().splitlines()


def next_prime(x):
    x |= 1
    while not is_prime_independent(x):
        x += 2
    return x


def rand_prime(lo, hi):
    return next_prime(rng.randrange(lo, hi))


def verify():
    checks = 0
    # Primorial literal really is the product of the primes <= 1000.
    assert main._PRIMORIAL == math.prod(main._PRIMES)
    assert list(main._PRIMES) == [n for n in range(2, 1001)
                                  if is_prime_independent(n)]
    checks += 2

    # Official sample, via the stdin fallback in a subprocess.
    sample = b"3\n360\n999999937\n1000000016000000063\n"
    expected = b"2 2 2 3 3 5\n999999937\n1000000007 1000000009\n"
    for _ in range(2):  # also proves byte-identical determinism
        out = subprocess.run([sys.executable, "-P", "-s", "main.py"],
                             input=sample, capture_output=True,
                             cwd=os.path.dirname(os.path.abspath(__file__)))
        assert out.stdout == expected, out.stdout
        checks += 1

    # Grader path logic: redirect /input and /output to a temp dir by
    # patching listdir/makedirs/open in-process (no sudo, main.py
    # itself is untouched).
    with tempfile.TemporaryDirectory() as tmp:
        os.mkdir(os.path.join(tmp, "input"))
        with open(os.path.join(tmp, "input", "case1.in"), "wb") as f:
            f.write(sample)
        real_open = builtins.open

        def fake_open(path, mode="r", *a, **kw):
            if isinstance(path, str) and path.startswith(("/input/", "/output/")):
                path = os.path.join(tmp, path[1:])
            return real_open(path, mode, *a, **kw)

        saved = (main.listdir, main.makedirs, builtins.open)
        main.listdir = lambda p: os.listdir(os.path.join(tmp, "input"))
        main.makedirs = lambda p, exist_ok=False: os.makedirs(
            os.path.join(tmp, "output"), exist_ok=True)
        builtins.open = fake_open
        try:
            main.main()
        finally:
            main.listdir, main.makedirs, builtins.open = saved
        with open(os.path.join(tmp, "output", "case1.out"), "rb") as f:
            assert f.read() == expected
        checks += 1

    # All n in 2..5000 against trial division.
    for n in range(2, 5001):
        rest, brute, p = n, [], 2
        while p * p <= rest:
            while rest % p == 0:
                brute.append(p)
                rest //= p
            p += 1
        if rest > 1:
            brute.append(rest)
        assert solve([n])[0] == " ".join(map(str, brute)), n
        checks += 1

    # Random n < 10**12: product / primality / order.
    xs = [rng.randrange(2, 10**12) for _ in range(2000)]
    for x, line in zip(xs, solve(xs)):
        check_line(x, line)
        checks += 1

    # Edge list (public 15, last one a near-2**31 semiprime) plus
    # pseudoprime / Carmichael traps and prime powers.  Known
    # factorisations are asserted exactly where listed.
    known = {
        2: [2], 3: [3], 4: [2, 2],
        2**62 - 1: [3, 715827883, 2147483647],
        2**62 - 57: [2**62 - 57],
        2**61: [2] * 61,
        3**39: [3] * 39,
        999999937**2: [999999937, 999999937],
        2047: [23, 89],
        561: [3, 11, 17],
        1105: [5, 13, 17],
        1729: [7, 13, 19],
        41041: [7, 11, 13, 41],
        1001: [7, 11, 13],
        4294967297: [641, 6700417],
        3215031751: [151, 751, 28351],
    }
    edges = [2, 3, 4, 2**62 - 1, 2**62 - 2, 2**62 - 57, 2**61, 3**39,
             999999937**2, 2047, 3215031751, 561, 1001, 4294967297,
             1000000007 * 1000000009,
             # smallest strong pseudoprimes to small base sets
             1373653, 25326001, 2152302898747, 3474749660383,
             341550071728321, 3825123056546413051,
             # Carmichael numbers
             1105, 1729, 41041,
             # prime powers: square of a prime > 2**28, cubes, p^2 q
             rand_prime(2**28, 2**31) ** 2,
             rand_prime(10**6, 2**20) ** 3,
             1000003**3,
             rand_prime(2**20, 2**21) ** 2 * rand_prime(2**20, 2**21),
             2**61 - 1]  # Mersenne prime
    for x, line in zip(edges, solve(edges)):
        fac = check_line(x, line)
        if x in known:
            assert fac == known[x], (x, fac)
        checks += 1
    print(f"verification: {checks} checks passed")
    return checks


def bench(name, xs, reps=5):
    data = ("\n".join([str(len(xs))] + list(map(str, xs))) + "\n").encode()
    times = []
    for _ in range(reps):
        t0 = time.perf_counter()
        out = main._solve(data)
        times.append(time.perf_counter() - t0)
    # Verify the timed output once (outside the timing).
    for x, line in zip(xs, out.decode().splitlines()):
        check_line(x, line)
    times.sort()
    print(f"{name:44s} median {times[len(times) // 2] * 1000:9.2f} ms"
          f"  (min {times[0] * 1000:.2f}, reps {reps})")
    return times[len(times) // 2]


def benchmarks():
    # Startup: interpreter + imports + trivial input, subprocess.
    here = os.path.dirname(os.path.abspath(__file__))
    times = []
    for _ in range(20):
        t0 = time.perf_counter()
        subprocess.run([sys.executable, "-P", "-s", "main.py"],
                       input=b"1\n2\n", capture_output=True, cwd=here)
        times.append(time.perf_counter() - t0)
    times.sort()
    print(f"{'startup (N=1, x=2, subprocess)':44s} median "
          f"{times[len(times) // 2] * 1000:9.2f} ms")

    bench("sample (3 numbers)", [360, 999999937, 1000000016000000063],
          reps=50)
    bench("128 semiprime, factors ~2^31 (worst case)",
          [rand_prime(2**30, 2**31) * rand_prime(2**30, 2**31)
           for _ in range(128)], reps=3)
    bench("128 semiprime, smallest factor ~2^28",
          [rand_prime(2**27, 2**28) * rand_prime(2**33, 2**34)
           for _ in range(128)], reps=3)
    bench("128 semiprime, smallest factor ~2^24",
          [rand_prime(2**23, 2**24) * rand_prime(2**37, 2**38)
           for _ in range(128)])
    primes, x = [], 2**62 - 57
    while len(primes) < 128:
        if is_prime_independent(x):
            primes.append(x)
        x -= 2
    bench("128 primes near 2^62", primes)
    smooth = []
    for _ in range(128):
        n = 1
        while n < 2**55:
            n *= rng.choice(main._PRIMES[:25])
        smooth.append(min(n, MAX_X) if n <= MAX_X else n // 2)
    bench("128 smooth (small prime factors)", smooth)

    mixed = []
    for i in range(128):
        kind = i % 8
        if kind == 0:
            mixed.append(rng.randrange(2, MAX_X))
        elif kind == 1:
            mixed.append(rand_prime(2**61, 2**62 - 1000))
        elif kind == 2:
            mixed.append(rng.choice(smooth))
        elif kind == 3:
            mixed.append(rand_prime(10**3, 10**6) * rand_prime(2**38, 2**41))
        elif kind == 4:
            while True:
                n = 1
                for _ in range(rng.choice((3, 4))):
                    n *= rand_prime(2**12, 2**20)
                if n <= MAX_X:
                    break
            mixed.append(n)
        elif kind == 5:
            mixed.append(rand_prime(2**26, 2**31) * rand_prime(2**26, 2**31))
        elif kind == 6:
            p = rand_prime(2**12, 2**20)
            mixed.append(p * p * rand_prime(2**12, 2**20))
        else:
            mixed.append(rng.randrange(2, 10**6))
    bench("128 mixed full-range style", mixed)

    powers = []
    for i in range(128):
        kind = i % 4
        if kind == 0:
            powers.append(rand_prime(2**30, 2**31) ** 2)
        elif kind == 1:
            powers.append(rand_prime(2**19, 2**20) ** 3)
        elif kind == 2:
            base, top = rng.choice(((2, 61), (3, 39), (5, 26), (7, 22)))
            powers.append(base ** rng.randrange(10, top + 1))
        else:
            p = rand_prime(2**19, 2**20)
            powers.append(p * p * rand_prime(2**19, 2**20))
    assert all(n <= MAX_X for n in powers)
    bench("128 prime powers", powers)


if __name__ == "__main__":
    verify()
    benchmarks()
