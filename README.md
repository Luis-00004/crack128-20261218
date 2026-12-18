# Crack 128 Big Numbers: Fastest Python Factorer

[![Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Luis-00004/crack128-20261218/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Luis-00004/crack128-20261218/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factor up to 128 integers below 2^62 into primes, as fast as pure
Python (stdlib only) allows. The grader reads `/input/<id>.in` and
writes `/output/<id>.out`; with no input file present, the program
falls back to stdin -> stdout.

## How it works

Per number, no cross-number batch GCD:

1. **Duplicate cache** — repeated inputs are factored once.
2. **Primorial peel** — one `gcd` against the product of the 168
   primes <= 1000 (a hex literal, so startup pays no sieve cost)
   reveals every distinct small prime factor at once; each is divided
   out with full multiplicity. A remainder <= 10^6 is then
   automatically prime. Bound 1000 was picked by measurement: the gcd
   costs ~4 us locally, versus ~30 us for bound 10000, while rho needs
   only ~40 iterations for a factor near 1000 anyway.
3. **Prime powers** — perfect-square (`isqrt`) and perfect-cube
   (float estimate, exact integer correction) checks, so squares and
   cubes never reach rho.
4. **Deterministic Miller-Rabin**, tiered by size: bases `2, 7, 61`
   below 4,759,123,141; `2, 3, 5, 7, 11` below 2,152,302,898,747;
   Sinclair's 7-base set `{2, 325, 9375, 28178, 450775, 9780504,
   1795265022}` above that (valid below 2^64). Strong-pseudoprime and
   Carmichael traps are caught — no tier tests a base set below its
   proven threshold.
5. **Brent's Pollard rho** with the gcd batched inside the iteration:
   difference products accumulate, reduced mod n every 4 steps, one
   gcd per 256 steps, advance phase unrolled by 4 (all measured
   against batch sizes 32-1024 and reduction intervals 1/2/4/8). If a
   batch gcd returns n, the batch is replayed step by step; if that
   also yields n, it restarts deterministically with the next
   polynomial constant and seed.

Fixed seeds throughout: output is byte-identical between runs.

## Run the sample

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## Verification and local benchmarks

`python3 bench.py` verifies correctness (7,033 checks: every n in
2..5000 against trial division, 2,000 random n < 10^12, the public
edge cases, smallest strong pseudoprimes to small base sets,
Carmichael numbers, prime powers, the stdin sample, and the
`/input` -> `/output` path with the directories redirected to a temp
dir) and then times categories mirroring the hidden tests. Every
timed output is also verified (product, primality via an independent
12-base Miller-Rabin, non-decreasing order).

Local medians (shared, throttled dev CPU — treat as relative, the
grader machine should be considerably faster):

| Category | Median |
|---|---:|
| Startup, N=1 (subprocess) | 52 ms |
| Sample (3 numbers) | 33 ms |
| 128 semiprimes, factors ~2^31 (worst case) | 6,046 ms |
| 128 semiprimes, smallest factor ~2^28 | 3,130 ms |
| 128 semiprimes, smallest factor ~2^24 | 842 ms |
| 128 primes near 2^62 | 39 ms |
| 128 smooth numbers | 3.4 ms |
| 128 mixed full-range style | 485 ms |
| 128 prime powers | 53 ms |

The all-2^31 semiprime row is far beyond what the hidden tests
contain ("a few" such products per test); it is reported honestly as
the pure-Python rho ceiling on this machine.
