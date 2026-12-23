# Erdős Problem #291 — exact census of gcd(a_n, L_n) = 1 to n = 10^10

**Outcome class: finite partial result (exact table extension).**
Problem #291 remains open; nothing here proves or disproves infinitude,
and no prize attaches to #291.

## Problem

Let $L_n = \operatorname{lcm}(1,\dots,n)$ and $a_n$ be defined by
$\sum_{k=1}^n 1/k = a_n / L_n$. Erdős Problem #291
(https://www.erdosproblems.com/291) asks whether
$\gcd(a_n, L_n) = 1$ occurs for infinitely many $n$ (the companion
question, $\gcd > 1$ infinitely often, is easy). Call $n$ **good** if
$\gcd(a_n,L_n)=1$ and $G(N) = \#\{1 \le n \le N : n \text{ good}\}$.

## Result

Exact census to $N = 10^{10}$, extending the previous exhaustive census
to $10^8$ (Erdős Problem a Day working report on #291, 26 July 2026,
which found $G(10^8) = 10{,}323{,}214$):

| $N$ | $G(N)$ |
|---|---|
| $10$ | 7 |
| $10^2$ | 37 |
| $10^3$ | 145 |
| $10^4$ | 2,641 |
| $10^5$ | 20,128 |
| $10^6$ | 138,902 |
| $10^7$ | 615,233 |
| $10^8$ | 10,323,214 |
| $10^9$ | **80,019,593** |
| $10^{10}$ | **421,152,353** |

New finite facts at $N = 10^{10}$ (all exact, from `intervals_1e10.txt`,
the complete list of 1,761 maximal good intervals in $[1,10^{10}]$):

- 27,033 zero pairs $(p,k)$ (see lemma) generate 28,029 bad intervals
  before merging.
- Longest good interval: $[6{,}146{,}739{,}131,\ 6{,}150{,}301{,}056]$,
  length 3,561,926.
- Largest good $n \le 10^{10}$: $6{,}562{,}483{,}667$; every
  $n$ in $[6{,}562{,}483{,}668,\ 10^{10}]$ is bad (a single merged bad
  interval of length 3,437,516,333 reaching the cutoff — macroscopic
  bad intervals such as $[2\cdot3^e, 3^{e+1})$ make such runs expected;
  this says nothing about $n > 10^{10}$).
- At $N=10^9$: 963 good intervals, longest
  $[610{,}534{,}681,\ 611{,}651{,}488]$ (length 1,116,808),
  largest good $n = 641{,}018{,}986$.

The counts oscillate strongly with the cutoff because single
prime-power intervals cover a macroscopic proportion of $[1,N]$;
no density or infinitude conclusion is drawn.

## Lemma and algorithm

**Lemma** (recorded on erdosproblems.com/291; proof reproduced here).
For a prime $p \le n$, write $q = p^e \le n < p^{e+1}$ and
$k = \lfloor n/q \rfloor \in \{1,\dots,p-1\}$ (leading base-$p$ digit).
Then $p \mid \gcd(a_n,L_n)$ iff $H_k \equiv 0 \pmod p$, where
$H_k = 1 + 1/2 + \dots + 1/k$.

*Proof.* $L_n = qM$ with $p \nmid M$. In
$a_n = \sum_{j=1}^n L_n/j$, every term with $q \nmid j$ is divisible
by $p$; the remaining indices are $j = rq$, $1 \le r \le k$, giving
$a_n \equiv M \sum_{r=1}^k r^{-1} = M H_k \pmod p$. Since $M$ is a unit
mod $p$ and $p \mid L_n$, the claim follows. ∎

Hence $n$ is bad iff it lies in some interval
$[k p^e, (k+1) p^e)$ with $p$ prime, $2 \le k \le p-1$,
$H_k \equiv 0 \pmod p$, $e \ge 1$ (note $H_1 = 1 \not\equiv 0$, and
$k = p-1$ always qualifies for odd $p$). The census enumerates all
such **zero pairs** $(p,k)$ with $kp \le N$:

- $2 \le k \le 18$: exact factorisation of the numerator of $H_k$
  (a zero pair needs $p \mid \operatorname{num}(H_k)$, $k < p \le N/k$);
- $k \ge 19$: segmented prime sieve to $p \le N/19$, scanning
  $S_k = k!\,H_k \bmod p$ via $S_k = kS_{k-1} + (k-1)!$,
  initialised at $k=18$ from the exact integers $18!$ and $18!H_{18}$,
  with Barrett reduction. $S_k = 0 \iff H_k \equiv 0 \pmod p$ for $k<p$.

Bad intervals are merged and complemented to give the good intervals.
Completeness: a bad $n \le N$ has a witness prime $p$ with leading
digit $k \ge 2$ and $kp \le n \le N$, so $(p,k)$ is enumerated above.

## Verification (independent code paths)

1. **Prior-art reproduction.** At $N=10^8$ the program reproduces the
   July 2026 census exactly: $G(10^8)=10{,}323{,}214$, 409 good
   intervals, longest good $[54{,}056{,}489, 54{,}294{,}791]$, largest
   good $85{,}817{,}885$, 3,342 zero pairs, and the SHA-256 of the byte
   mask $\mathrm{bad}[0..10^8]$ is
   `da51cc67e4c6912abe8a825998bb92d6403ce07721a290b54a2146ff3f7e73e3`,
   identical to the digest published in that report.
2. **Alternative C implementation** (`alt_census.c`): bitset marking,
   plain `%` recurrence for every prime $p \le N/2$, no $k\le18$
   factorisation and no Barrett reduction. At $N=10^9$ its interval
   list is byte-identical to `census.c`'s (`diff` clean).
3. **Python verifier** (`verify.py`): recomputes all statistics from
   the interval file; direct exact $\gcd(a_n,L_n)$ via
   `Fraction`/`lcm` for $n \le 2000$; an independent Python interval
   sieve ($H_k$ as a sum of modular inverses, not the factorial
   recurrence) for $n \le 2{,}000{,}000$; negative controls
   (mutated interval lists are detected).

Honest limit: the $10^{10}$ run itself is a single implementation;
it is validated by (1)–(3) at $10^8$–$10^9$ and by the shipped
interval list's internal consistency, not by a second $10^{10}$ run.
`FULL=1 ./run.sh` reruns it (≈2 min under load on the authoring
machine, single thread).

## Novelty check (24 December 2026)

- erdosproblems.com/291 lists the infinitude question as open; the
  December 2026 progress on #291 (Agustin, verified 13 Dec 2026 on
  Erdős Problem a Day; Palomar PALOMAR-2026-12-15-000056) proves the
  bad set has upper density 1 unconditionally — it does not resolve
  infinitude of good $n$ and contains no census beyond $10^5$ direct
  computation.
- Web searches on 2026-12-24 for a #291 census at $10^9$ or beyond
  found none; the largest exhaustive census found is the July 2026
  report's $10^8$ (OEIS A110566 b-file reaches only $10^4$).
  This is a search result, not a proof that no other computation exists.

## Reproduce

```
./run.sh          # build; 10^8 mask-hash check; 10^9 main+alt diff; verify.py
FULL=1 ./run.sh   # additionally rerun 10^10 and diff against shipped intervals
```

## Authorship / AI disclosure

Signed David Balsa <davidbp87@gmail.com>. The work was carried out by
an AI agent (Muse Spark 1.3) at David Balsa's direction; he authorised
it and its publication but has not personally checked the mathematics.
Not human peer reviewed. Finite partial result only: #291 remains open.
