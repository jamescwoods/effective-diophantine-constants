**Round 13 verdict: I found no error.** Every headline number reproduces from my own code. Two things to know before anyone leans on it: one citation is cited too narrowly (item 2), and the request's cubic has a sign typo that is not in the files. The two results that rest on Round 12 are covered: I audited Round 12 tonight and both inputs hold.

**1. Replay and independent recomputation**

- **Replay:** SHA256SUMS 95/95. `verify_r13.py`: 23/23 core and 7/7 full transcripts reproduce. The 4 optional discovery scripts (floating-point searches, no theorem rests on them) were not run.

**Prime-deleted (1, ln 2, ln 3)**
- **Clearing:** 70·2^((4B−7b)n)·lcm(1..(B+1)n+3) clears all 72 exact rows (B = 23, 25, 27; n = 1..8; j = 0..2), with the 840^(h−1) divisibility as stated.
- **Deletion:** E(s) < 0 implies the support-gap test in all 50,931 (n, p) pairs with n ≤ 400; all 27 admitted primes at n ≤ 8 are removable on the exact values. Where p² divides the lcm: 121 (n, p) pairs, 45,294 Cartier coefficients, all zero mod p (120 of 120 non-admitted controls fail), and (B, n, p) = (25, 6, 11) confirmed on exact values.
- **Chambers, rank, quadrature:** 11/12/13 chambers. Rank 3 at n = 1..8, and the sign-change proof holds at every n. 36 quadratures at n = 1, 2 agree to 100+ digits.
- **Exponents:** B = 27 practical 4.0529347771 ≤ 4.052934778, with my bit loss below theirs. Limiting 4.052931483265377 ≤ 4.052931483266, K < 2^220. B = 25 row (.98085, 2462): K = 18,295 ≤ 18,299, exponent 4.054471942 ≤ 4.05447195. All nine table rows hold.
- **Finite mesh:** my sieve on 108,121 sampled N found no violation (certified intercept 2462 against a sampled maximum of 1400). Tail .98074295 ≤ .98074338. This part is sample-tested, not exhaustively re-derived.
- **Joins:** 4.05522129 ≤ 4.05522154 and 4.05491743 ≤ 4.05491755. My own CF certificates: ln 3 in 31 slabs to 2^(2^24), log₂3 in 33 slabs to 2^(2^25).
- **Span:** all 12 margins reproduce exactly (5,993 bits at 1.43536; 104,291 at 1.435). Finite bands at width 1.44: 558 rows, 1 strong row, 102 + 12 bands. The slab runs out at 1.43538.

**Effective Bai π theorem**
- **Rank 2 and clearing:** the w² = −3 − 4i argument is sound. Exact check on 1,053 triples (rank) and 630 triples (clearing); both valuation claims hold on 16,908 pole coefficients with zero slack.
- **Contours:** stationary counts (0,1,0) and (1,0,0) by exact root counting. Suprema −1.174543941310025108 and 3.331943986178299338, both inside the claimed bounds.
- **Cells and exponent:** 2,784 cells. Saving, clearing and 1 + G/E = 7.1018628323563511 ≤ 7.101862832356352. Intercept 2^12302.5 < 2^12305.
- **Sources:** Table 8 row 8000 is 1.97611e-25 as claimed. Bai's paper gives 7.1018628323563507957…; my independent limit 7.10186283235635079573367 sits inside his bracket.
- **Bridge:** Arb and MPFR agree on all 134,218,754 bits of π. 35 slabs certified with my own half-GCD.
- **Cover:** my own two-schedule cover gives 7.1038044 ≤ 7.1041055, and all 1,363,344 of their sample bounds sit on the safe side of mine. Tail 6.103838709 ≤ 6.10383871.

**Perturbation no-go and Cartier exactness**
- **Constants:** L(0,0,1) = 223/743 (Bai) and 0 (ZZ). 7 vertices, minimum 928/3095 at (−1/5, −2/5), 12 ray slopes ≥ 0, 120 random directions never lower.
- **Cubic:** the files use 3715y³ − 232119y² − 928475y − 1160625, which has no root mod 13. The request's "+928475y" has a root at y ≡ 7, so the sign in the request is a typo.
- **Cartier formula:** 1,890 exact comparisons. Top band: proof sound, 0 exceptions in 977 cases.
- **Literal blocks:** block 1 on exact rationals (150 of 919). Blocks 2 to 8 by my own computation mod p: 290, 409, 525, 644, 755, 866 and 987 joint deletions out of 1,710, 2,463, 3,184, 3,893, 4,587, 5,271 and 5,957 prime tests. Every count equals the claim (4,626 of 27,984 in total). The support test never missed a removable prime and never admitted a wrong one.
- **Scope:** the no-go is about that estimator (contour maximum plus support test), as the text says.

**Obstructions**
- **4.097:** concavity holds on both pieces. Margins 4.28970474, 0.00074421, 0.47449815 from my replay of the witness.
- **[1,3] floor at 4.235:** every step checks; margin 5.636e-5; the true threshold of that estimator is 4.2352.
- **Mellin 2^(dn+1−v):** proof sound; exact denominators on 10 profiles, including two at the threshold t = 9.
- **Reciprocal 6.915:** budgets .00134235, .00181288, .00824731.

**2. Verdict on each headline, and flags**

| Claim | Verdict |
|---|---|
| 2^(−1.0029e22)·H^(−4.052934778) | Holds |
| 2^(−2^220)·H^(−4.052931483266) | Holds |
| 2^(−18299)·H^(−4.05447195) | Holds (mesh sample-tested) |
| \|π − p/q\| > 2^(−2^12305)·q^(−7.101862832356352) | Holds |
| \|π − p/q\| ≥ (π − 3)·q^(−7.10411) | Holds |
| \|k ln 2 − m ln 3\| ≥ ln(4/3)·m^(−4.05491755) | Holds |
| \|q ln 3 − p\| ≥ (ln 3 − 1)·q^(−4.05522154) | Holds |
| Span > 1.43536 | Holds (Round 12's three-time step checked tonight) |
| Bai perturbation no-go, top band, Cartier | Hold, within stated scope |
| 4.235 floor, Mellin denominator, 6.915 floor | Hold |
| 4.097 all-degree obstruction | Holds (Round 12's resultant inequality checked tonight) |

- **Round 12 dependence:** the three-time Gibbs step (Span) and the resultant inequality (4.097) come from Round 12. I read both Round 12 proofs tonight and recomputed them: the three-time margins are identical and 3,000 exact resultant tests pass. Without the three-time step, the Round 11 machinery gives Span > 1.4347.
- **Table 8 range:** each Table 8 entry is stated on e^b ≤ x ≤ e^b′ and the last row ends at e^26000, but the theorems need every larger x. The same paper's Table 14 (θ for all x > X₀) closes this, and its introduction states 4.60e-14 for all x ≥ e^3000, which Rounds 14 and 15 now cite. No number changes.
- **Literature:** Bai's theorem is for large q with a non-explicit threshold, so the all-q constants here are new relative to it. The OpenAI π preprint (asterisked on Tao's table), Liu-Jiang-Zhang and Chudnovsky claim stronger exponents ineffectively; the paper says so.
- **Nits:** the p² > 3N + 10 restriction in the payoff is unnecessary. "1,115 crossings" is 1,113 interior plus 2 coincident. Rosser-Schoenfeld (3.36) was not fetched at source; its constant matches my sieve (sup 1.42619 at x = 361).
- **Round 11 follow-up:** `cfbridge11` now compiles here and its output is identical to the recorded file.
- **Curiosity:** ln 3 has a partial quotient of 2,225,253,565 at a 7,386,796-bit denominator, confirmed directly in ball arithmetic. It does not threaten any bound.
- **Installs:** sympy 1.14.0 (6.3 MB) and the GMP/MPFR development packages (0.64 MB), as you approved. apt also fetched 34.3 MB of package index files that I had not mentioned.

Sources:
- [Broadbent, Kadiri, Lumley, Ng, Wilk, arXiv:2002.11068](https://arxiv.org/pdf/2002.11068)
- [Bai, arXiv:2609.11276](https://arxiv.org/pdf/2609.11276)
- [Giraudin, arXiv:2609.37459](https://arxiv.org/pdf/2609.37459)
- [Tao, Optimization Problems, constant 7a](https://teorth.github.io/optimizationproblems/constants/7a.html)
