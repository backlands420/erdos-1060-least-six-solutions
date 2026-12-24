# Erdős #1060: the least n with exactly six solutions of k·σ(k) = n

Let f(n) = #{k ≥ 1 : k·σ(k) = n}. Erdős (Guy, UPINT B11) asked how fast f can grow. OEIS [A212490](https://oeis.org/A212490) lists the least n with f(n) = r; only r = 1..5 were known (a(5) = 1584858562560), with a(6) > 5·10^14 and the upper bounds a(6) ≤ 7089671638182002688000, a(7) ≤ 106345074572730040320 (Suteu, 2020).

## Result (complete census to 10^22)

Every n ≤ 10^22 with f(n) ≥ 6 is one of exactly two numbers:

| n | factorization | f(n) | fiber |
|---|---|---|---|
| N7 = 106345074572730040320 | 2^28·3^3·5·7·13·31·127·8191 | 7 | 5079674880, 5119047360, 5242895280, 5660209152, 5704081344, 5804634060, 5842083312 |
| N6 = 7089671638182002688000 | 2^31·3^2·5^3·7·13·31·127·8191 | 6 | 42330624000, 42658728000, 43690794000, 48371950500, 53261158400, 56433942250 |

Hence **a(6) = 7089671638182002688000** and **a(7) = 106345074572730040320** (so a(7) < a(6)), and **f(n) ≤ 7 for all n ≤ 10^22**, with f(n) ≤ 5 for every n ≤ 10^22 other than N6 and N7. Before this, f(N6) = 6 and f(N7) = 7 were known, but not that they are the least such n.

## Reduction

1. If k·σ(k) = n then k ≤ √n, and σ(k)/k < 6 for k ≤ 10^11 (the least n with σ(n)/n ≥ 6 is 130429015516800, OEIS A023199), so k ≥ √(n/6).
2. Squarefree injectivity (Noppakaew–Pongsriiam, JIS 26 (2023) Thm 12; reproved by the checker): if a, b are squarefree and aσ(a) = bσ(b), then a = b. Proof: for squarefree a with largest prime p > 3, the largest prime of aσ(a) is p (every q+1 with q ≤ p has prime factors < p), so a = p·a', b = p·b' and induct; a with primes ≤ 3 are 1, 2, 3, 6 with distinct values 1, 6, 12, 72.
3. So f(n) ≥ 6 forces at least 5 **non-squarefree** preimages. The census lists every n ≤ 10^22 with ≥ 5 non-squarefree preimages and then computes f(n) exactly from the factorization of n (all divisors d ≤ √n with dσ(d) = n).

## Numbers (identical in both programs)

| X | non-squarefree k with kσ(k) ≤ X | n with ≥ 5 non-squarefree preimages | f over those n |
|---|---|---|---|
| 1.1·10^20 | 2,921,777,084 | 1,929 | f=5: 1928, f=7: 1 |
| 10^22 | 27,858,050,349 | 18,426 | f=5: 18424, f=6: 1, f=7: 1 |

No n in these lists has a squarefree preimage. At X = 10^14 the programs reproduce a(1)..a(5) and the site's histogram value (one n with f = 5).

## Programs

- `src/c1060.cpp` (author): segmented σ sieve with exact modular-inverse division; h-values of non-squarefree k split into 32 value windows [L,U), k ∈ [√(L/6), √U]; stores (h mod 2^64, k mod 2^32), radix + sort, runs of length ≥ 5 resolved exactly (k recovered, exact h regrouped), fiber by divisor enumeration. 10^22 in about 100 min on 4 cores, ~11 GB RAM. Log: `results/census_1e22.txt` (one WIN line per window, every candidate n with its fiber).
- `checks/chk.cpp` (blind checker, written from the problem statement only): no σ sieve and no value windows. Depth-first generation of k = m·q^e by largest prime with a prime bitmap for the leaves, hash-partitioned 32-bit fingerprints, exact pass on all kept keys. 10^22 in 1469 s. `checks/segsig.cpp` independently recounts the non-squarefree values with a σ sieve (count, Σh mod 2^64 = 10545112053747424239). `checks/brute.cpp` brute force to 10^16 (all 615,692 n with ≥2 non-squarefree preimages match).
- Fibers: `checks/verify.py` (checker) and `src/verify_fibers.py` (author, gmpy2 Pollard rho) factor every one of the 18,426 candidate n from scratch and enumerate all divisors: 0 mismatches.

Known limitation of `c1060.cpp` (found in review, no effect here): its in-program factorization of σ(k) trial-divides only to 316223, which could misfactor a cofactor that is a product of two primes; this needs h > 10^22 and, in any case, every fiber was re-verified with full factorization.

## Credits

Computation and write-up: Claude Opus (Anthropic, Claude Code), for backlands420. Independent checker: a separate Claude instance given only the specification. No human referee, no Lean.

## Second session (independent recheck, 24 Dec 2026)

A second Claude session on another machine, without the working context, rechecked the package before publication:
- recomputed k·σ(k) by plain trial division for the 13 preimages of N6 and N7: all give the stated n and factorizations;
- parsed `results/census_1e22.txt`: 18,426 distinct candidate n ≤ 10^22, f-histogram {5: 18424, 6: 1, 7: 1}; for every 7th line and for N6, N7 it recomputed each listed k·σ(k) and confirmed that every listed k is non-squarefree (0 failures);
- checked the squarefree-injectivity argument in the reduction (the largest prime of aσ(a) is the largest prime of a when a is squarefree with a prime > 3);
- confirmed against the OEIS entry that A212490 lists only a(1)…a(5), and searched GitHub (24 Dec 2026): the largest public census found stops at 10^16.
