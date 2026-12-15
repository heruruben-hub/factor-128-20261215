# factor-128-20261215
[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/heruruben-hub/factor-128-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/heruruben-hub/factor-128-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
`u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`.

`main.py` (Python 3.13, standard library only) reads the single test
file in `$MAKEFUN_INPUT_DIR` (default `/input`), factors each of the
up to 128 integers (2 <= X <= 2^62 - 1), and writes the prime factors
of each, in non-decreasing order with multiplicity, one line per
input, to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR`
(default `/output`). With no input file present it falls back to
stdin/stdout for local checks:

```
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## How it factors

1. **Small factors** up to 47 are stripped with one `math.gcd`
   against their primorial instead of fifteen trial divisions.
2. **Perfect squares** are caught with `math.isqrt`, so a square of a
   large prime never reaches rho.
3. **Deterministic Miller-Rabin** decides primality: bases (2, 3)
   below 1,373,653, bases (2, 7, 61) below 2^32, and the seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) proven for all
   integers below 2^64. Strong pseudoprimes and Carmichael numbers
   are classified correctly, and most composites fail the first base
   after a single C-level `pow`.
4. **Batch trial division**: `primorial.bin` (3,572 bytes) holds the
   product of every prime up to 20,000 as a little-endian integer.
   One gcd against it finds every prime factor up to 20,000 at once;
   the squarefree kernel it returns is factored recursively and each
   of its primes divided out completely. A remainder below 20,001^2
   with no factor up to 20,000 must be prime. The table is loaded
   lazily, only when a composite actually needs it, and the program
   stays correct (just slower) if the file is missing.
5. **Short Fermat search** (48 steps, filtered by square residues
   modulo 64) splits a product of two close large primes instantly.
6. **Pollard's rho with Brent's cycle search**, a gcd every 64 steps
   and the difference product reduced modulo n every four steps
   (the fastest arrangement measured). A collapsed batch is replayed
   step by step; a further failure restarts rho with the next fixed
   polynomial. All start values are fixed, so repeated runs write
   byte-identical output.

Results are cached per distinct input value, so repeated numbers are
factored once. The whole repository is about 14 KiB, far under the
1 MiB cap.

---
<sub>Entered on [make.fun](https://make.fun/?ref=kh6903y0&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
