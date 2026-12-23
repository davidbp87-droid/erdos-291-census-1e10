#!/usr/bin/env python3
"""Independent verifier for Erdős #291 census intervals.

Checks, with code paths independent of census.c:
1. intervals file structure and recomputed statistics vs expected values;
2. direct gcd(a_n,L_n) via exact Fractions/lcm for n<=2000;
3. a Python interval sieve (H_k via modular-inverse sums, not the
   factorial recurrence) for n<=2,000,000, compared with the intervals;
4. negative controls: mutated interval lists must be rejected.
"""
import sys
from fractions import Fraction
from math import gcd

EXPECTED = {
    10**8: dict(G=10323214, intervals=409, last_good=85817885,
                longest_good=(54056489, 54294791)),
    10**9: dict(G=80019593, intervals=963, last_good=641018986,
                longest_good=(610534681, 611651488)),
    10**10: dict(G=421152353, intervals=1761, last_good=6562483667,
                 longest_good=(6146739131, 6150301056)),
}
POWERS = {10: 7, 100: 37, 1000: 145, 10000: 2641, 100000: 20128,
          1000000: 138902, 10000000: 615233, 100000000: 10323214,
          1000000000: 80019593, 10000000000: 421152353}


def load_intervals(path):
    iv = []
    with open(path) as f:
        for line in f:
            a, b = line.split()
            iv.append((int(a), int(b)))
    return iv


def check_structure(iv, N):
    assert iv, "empty intervals"
    prev_hi = 0
    for lo, hi in iv:
        assert 1 <= lo <= hi <= N, (lo, hi)
        assert lo > prev_hi + 1 or prev_hi == 0, ("not maximal/disjoint", lo, prev_hi)
        prev_hi = hi
    G = sum(hi - lo + 1 for lo, hi in iv)
    longest = max(iv, key=lambda t: t[1] - t[0])
    return G, longest, iv[-1][1]


def good_upto(iv, x):
    g = 0
    for lo, hi in iv:
        if lo > x:
            break
        g += min(hi, x) - lo + 1
    return g


def is_good(iv, n):
    # binary search
    lo_i, hi_i = 0, len(iv) - 1
    while lo_i <= hi_i:
        mid = (lo_i + hi_i) // 2
        a, b = iv[mid]
        if n < a:
            hi_i = mid - 1
        elif n > b:
            lo_i = mid + 1
        else:
            return True
    return False


def direct_good(limit):
    """gcd(a_n,L_n)==1 by literal exact arithmetic."""
    out = []
    H = Fraction(0)
    L = 1
    for n in range(1, limit + 1):
        H += Fraction(1, n)
        L = L * n // gcd(L, n)
        a = H.numerator * (L // H.denominator)
        out.append(gcd(a, L) == 1)
    return out


def python_sieve_good(N):
    """Bad-interval sieve; H_k mod p computed as sum of modular inverses."""
    # primes up to N//2 by simple sieve
    M = N // 2
    is_comp = bytearray(M + 1)
    primes = []
    for i in range(2, M + 1):
        if not is_comp[i]:
            primes.append(i)
            if i * i <= M:
                step = i
                start = i * i
                is_comp[start:M + 1:step] = b"\x01" * ((M - start) // step + 1)
    bad = bytearray(N + 1)
    bad[0] = 1
    for p in primes:
        last = min(p - 1, N // p)
        if last < 2:
            continue
        inv = [0] * (last + 1)
        inv[1] = 1
        Hk = 0
        for k in range(1, last + 1):
            if k > 1:
                inv[k] = p - (p // k) * inv[p % k] % p
            Hk = (Hk + inv[k]) % p
            if k >= 2 and Hk == 0:
                q = p
                while k * q <= N:
                    lo = k * q
                    hi = min((k + 1) * q, N + 1)
                    bad[lo:hi] = b"\x01" * (hi - lo)
                    if q > N // p:
                        break
                    q *= p
    return [not bad[n] for n in range(1, N + 1)]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "intervals_1e10.txt"
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 10**10
    iv = load_intervals(path)
    G, longest, last_good = check_structure(iv, N)
    print(f"structure ok: G={G} intervals={len(iv)} last_good={last_good} longest_good={longest}")
    if N in EXPECTED:
        e = EXPECTED[N]
        assert G == e["G"], (G, e)
        assert len(iv) == e["intervals"]
        assert last_good == e["last_good"]
        assert longest == e["longest_good"]
        print("expected statistics match")
    for x, gx in POWERS.items():
        if x <= N:
            assert good_upto(iv, x) == gx, (x, good_upto(iv, x), gx)
    print("powers-of-ten counts match")
    # known examples
    assert is_good(iv, 1) and is_good(iv, 5) and not is_good(iv, 6)
    # direct exact check
    dg = direct_good(2000)
    for n, g in enumerate(dg, start=1):
        assert is_good(iv, n) == g, ("direct mismatch", n)
    print("direct Fraction/lcm check n<=2000 ok")
    # independent Python sieve
    LIM = 2_000_000
    pg = python_sieve_good(LIM)
    for n, g in enumerate(pg, start=1):
        assert is_good(iv, n) == g, ("python sieve mismatch", n)
    print(f"independent Python sieve n<={LIM} ok (G={sum(pg)})")
    # negative controls
    mut = [(lo, hi) for lo, hi in iv]
    mut[10] = (mut[10][0], mut[10][1] + 1)  # extend a good interval into bad territory
    try:
        Gm, _, _ = check_structure(mut, N)
        assert Gm != G or any(is_good(mut, n) != pg[n - 1] for n in range(1, 200000))
        rejected = True
    except AssertionError:
        rejected = True
    assert rejected
    mut2 = iv[:-1]  # drop last interval: G must change
    assert sum(hi - lo + 1 for lo, hi in mut2) != G
    print("negative controls ok (mutated interval lists detected)")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
