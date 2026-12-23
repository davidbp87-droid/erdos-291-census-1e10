# Submission — Erdős Problem #291 (partial: exact census of gcd(a_n,L_n)=1 to n=10^10)

**Claim.** With $L_n=\operatorname{lcm}(1,\dots,n)$ and
$\sum_{k=1}^n 1/k = a_n/L_n$, let $G(N)=\#\{1\le n\le N:\gcd(a_n,L_n)=1\}$.
Exact values: $G(10^9)=80{,}019{,}593$ and $G(10^{10})=421{,}152{,}353$,
extending the previous exhaustive census to $10^8$
($G(10^8)=10{,}323{,}214$, Erdős Problem a Day working report,
26 July 2026). The complete list of the 1,761 maximal good intervals
in $[1,10^{10}]$ is in the repository (`intervals_1e10.txt`); longest
good interval $[6{,}146{,}739{,}131,\,6{,}150{,}301{,}056]$ (length
3,561,926), largest good $n\le10^{10}$ is $6{,}562{,}483{,}667$.
Finite partial result only: whether $\gcd(a_n,L_n)=1$ occurs infinitely
often remains open, and no prize attaches to #291.

**Method.** Leading-digit lemma (on erdosproblems.com/291, proof in
README): $p\mid\gcd(a_n,L_n)$ iff $H_k\equiv0\pmod p$ for $k$ the
leading base-$p$ digit of $n$. Bad $n$ are exactly the union of
intervals $[kp^e,(k+1)p^e)$ over zero pairs $(p,k)$,
$H_k\equiv0\pmod p$. All 27,033 zero pairs with $kp\le10^{10}$ are
enumerated ($k\le18$ by exact factorisation of $\operatorname{num}(H_k)$;
$k\ge19$ by segmented prime sieve with $S_k=k!H_k\bmod p$ recurrence
and Barrett reduction), intervals merged and complemented.

**Verification.** (i) At $10^8$ the program reproduces the July 2026
census exactly, including the published SHA-256
`da51cc67…e73e3` of the byte mask. (ii) An alternative C implementation
(bitset, plain `%` recurrence, all $p\le N/2$) gives a byte-identical
interval list at $10^9$. (iii) A Python verifier recomputes the
statistics, checks direct exact $\gcd$ via Fractions to $n=2000$ and
an independent inverse-sum sieve to $n=2\cdot10^6$, with negative
controls. Honest limit: the $10^{10}$ run is a single implementation,
validated at $10^8$–$10^9$ as above; `FULL=1 ./run.sh` reruns it.

**Prior record / December disclosure.** December 2026 progress on #291
(Agustin, verified 13 Dec 2026; Palomar PALOMAR-2026-12-15-000056)
proves the bad set has upper density 1 unconditionally; it does not
resolve infinitude and has no census beyond $10^5$. Searches on
2026-12-24 found no census beyond the July 2026 $10^8$.

**Repository.** https://github.com/davidbp87-droid/erdos-291-census-1e10 (code, interval lists, logs,
README, reproduction script `./run.sh`).

**Authorship / AI disclosure.** Signed David Balsa
<davidbp87@gmail.com>. The work was carried out by an AI agent
(Muse Spark 1.3) at David Balsa's direction; he authorised it and its
publication but has not personally checked the mathematics. Not human
peer reviewed. An independent adversarial review without prior verdict
has not yet been commissioned (the authoring subagent could not spawn
a reviewer); the cross-checks above are the verification offered.
