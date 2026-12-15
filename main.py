"""Fastest-Python factorer for up to 128 integers below 2^62.

Strategy, in order for each number (results are cached, so a repeated
input is factored once):

1. Strip prime factors up to 47 with a single gcd against their
   primorial (the gcd runs in C and replaces fifteen trial divisions).
2. A perfect-square check with math.isqrt, which also disposes of
   squares of large primes instantly.
3. Deterministic Miller-Rabin: bases (2, 3) below 1,373,653, bases
   (2, 7, 61) below 2^32, and the seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) that are proven
   to decide every integer below 2^64.  Strong pseudoprimes and
   Carmichael numbers are therefore classified correctly.  Most
   composites already fail the first base, so they cost one pow().
4. Batch trial division: one gcd against the primorial, the product
   of every prime up to 20,000, built once at runtime by a sieve and
   a product tree (about 2 ms, lazily, only if a composite needs it).
   That single C-level gcd finds every prime factor up to 20,000 at
   once; the squarefree kernel it returns is factored recursively
   and each of its primes is divided out completely.  A remainder
   below 20,001^2 with no factor up to 20,000 must be prime.
5. A short Fermat search (48 steps, filtered by square residues
   modulo 64) for large remainders, which splits a product of two
   close primes immediately.
6. Pollard's rho with Brent's cycle search and a gcd every 64 steps;
   the difference product is reduced modulo n every four steps,
   which measured fastest.  If a batch ever collapses to n itself,
   the batch is replayed step by step, and in the worst case rho
   restarts with a different polynomial.  The start values and
   polynomials are fixed, so two runs write identical bytes.

Input/output follow the grader: the only file in $MAKEFUN_INPUT_DIR
(default /input) is read and the answer written to the matching .out
file in $MAKEFUN_OUTPUT_DIR (default /output).  If there is no input
file, the program falls back to reading stdin and writing stdout,
which is handy for local checks.
"""

import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
P_SMALL = 614889782588491410  # product of SMALL
TABLE_BOUND = 20000  # primorial covers every prime up to this
_SQUARE_RESIDUES_64 = 0x202021202030213

_cache = {}
_primorial = None  # built lazily on the first composite that needs it


def _build_primorial():
    """Product of every prime <= TABLE_BOUND, via sieve + product tree.

    The primorial is 28,574 bits; building it costs about 2 ms once,
    far inside the grader's time cap, so no data file is shipped.
    A product tree (pairwise multiplication) beats folding the primes
    into one growing accumulator.
    """
    global _primorial
    bound = TABLE_BOUND
    composite = bytearray(bound + 1)
    for i in range(2, isqrt(bound) + 1):
        if not composite[i]:
            composite[i * i:bound + 1:i] = \
                b"\x01" * ((bound - i * i) // i + 1)
    level = [i for i in range(2, bound + 1) if not composite[i]]
    while len(level) > 1:
        nxt = [level[i] * level[i + 1]
               for i in range(0, len(level) - 1, 2)]
        if len(level) & 1:
            nxt.append(level[-1])
        level = nxt
    _primorial = level[0]
    return _primorial


def _is_prime(n):
    """Deterministic Miller-Rabin; n is odd, > 47, no factor <= 47."""
    if n < 1373653:
        bases = (2, 3)
    elif n < 4294967296:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def _rho(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    for c, y in ((1, 2), (2, 3), (3, 5), (5, 7), (7, 11), (11, 13)):
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        lim = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = 64 if r - k >= 64 else r - k
                if lim == 64:
                    for _ in range(16):
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        q %= n
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 64
            r <<= 1
        if g < n:
            return g
        # The whole batch collapsed modulo n: replay it step by step.
        for _ in range(lim):
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if 1 < g < n:
            return g
        # Otherwise retry with the next polynomial.
    raise ArithmeticError("rho failed")  # unreachable in practice


def _fermat(n):
    """Split n if it is a product of two close primes, else return 0."""
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(48):
        if (_SQUARE_RESIDUES_64 >> (b2 & 63)) & 1:
            b = isqrt(b2)
            if b * b == b2 and a - b > 1:
                return a - b
        b2 += 2 * a + 1
        a += 1
    return 0


def _factor(n, out, use_table):
    """Append the prime factors of n (unsorted) to out."""
    if n == 1:
        return
    hit = _cache.get(n)
    if hit is not None:
        out.extend(hit)
        return
    original = n
    start = len(out)

    g = gcd(n, P_SMALL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    break
                g //= p
                if g == 1:
                    break
        if n == 1:
            _cache[original] = tuple(sorted(out[start:]))
            return

    # n > 1 and coprime to every prime up to 47.
    if n < 2809:  # 53^2: a composite here would have a factor <= 47
        out.append(n)
        _cache[original] = tuple(sorted(out[start:]))
        return
    r = isqrt(n)
    if r * r == n:
        _factor(r, out, use_table)
        _factor(r, out, use_table)
        _cache[original] = tuple(sorted(out[start:]))
        return
    if _is_prime(n):
        out.append(n)
        _cache[original] = tuple(sorted(out[start:]))
        return

    # n is composite.  Batch trial division up to TABLE_BOUND.
    splits_use_table = use_table
    if use_table:
        primorial = _primorial
        if primorial is None:
            primorial = _build_primorial()
        if primorial:
            g = gcd(n, primorial)
            # Whatever remains after this stage, and both halves of any
            # later split, are coprime to every prime up to the bound,
            # so the table never needs consulting again below here.
            splits_use_table = False
            if g > 1:
                kernel = []
                _factor(g, kernel, False)  # g is squarefree
                for p in kernel:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                if n == 1:
                    _cache[original] = tuple(sorted(out[start:]))
                    return
                if n < (TABLE_BOUND + 1) * (TABLE_BOUND + 1):
                    out.append(n)
                    _cache[original] = tuple(sorted(out[start:]))
                    return
                r = isqrt(n)
                if r * r == n:
                    _factor(r, out, False)
                    _factor(r, out, False)
                    _cache[original] = tuple(sorted(out[start:]))
                    return
                if _is_prime(n):
                    out.append(n)
                    _cache[original] = tuple(sorted(out[start:]))
                    return

    if n >= 1 << 58:
        d = _fermat(n)
        if d:
            _factor(d, out, splits_use_table)
            _factor(n // d, out, splits_use_table)
            _cache[original] = tuple(sorted(out[start:]))
            return
    d = _rho(n)
    _factor(d, out, splits_use_table)
    _factor(n // d, out, splits_use_table)
    _cache[original] = tuple(sorted(out[start:]))


def solve(numbers):
    """Return a list of sorted prime-factor tuples, one per input."""
    answers = []
    for n in numbers:
        hit = _cache.get(n)
        if hit is None:
            out = []
            _factor(n, out, True)
            hit = tuple(sorted(out))
            _cache[n] = hit
        answers.append(hit)
    return answers


def _render(numbers):
    lines = [" ".join(map(str, factors)) for factors in solve(numbers)]
    return ("\n".join(lines) + "\n").encode()


def _parse(data):
    fields = data.split()
    if not fields:
        return []
    count = int(fields[0])
    return list(map(int, fields[1:1 + count]))


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(input_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(input_dir, name), "rb") as fh:
            data = fh.read()
        answer = _render(_parse(data))
        try:
            with open(os.path.join(output_dir, name[:-3] + ".out"),
                      "wb") as fh:
                fh.write(answer)
        except FileNotFoundError:
            os.makedirs(output_dir, exist_ok=True)
            with open(os.path.join(output_dir, name[:-3] + ".out"),
                      "wb") as fh:
                fh.write(answer)
    else:
        chunks = []
        while True:
            chunk = os.read(0, 65536)
            if not chunk:
                break
            chunks.append(chunk)
        os.write(1, _render(_parse(b"".join(chunks))))


if __name__ == "__main__":
    main()
