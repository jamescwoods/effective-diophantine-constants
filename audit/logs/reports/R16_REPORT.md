**Round 16 verdict: I found no error, and every headline number reproduces. But the ζ(2) record is conditional.** μ(ζ(2)) ≤ 4.602050978753 stands only if Lemma 6.20 of Leibtag et al. is right, and that lemma's printed proof is two lines that defer to a supplement. The ζ(3) bound rests in the same way on their Appendix B.4. Everything else in Round 16 is independent of that preprint.

**1. What holds, and what it rests on**

| Claim | Verdict | Uses Leibtag et al.? |
|---|---|---|
| CMF ζ(2), two mates: 2^(−2^199) q^(−3.602050978753); (2 − ζ(2)) q^(−3.609774) | Holds if Lemma 6.20 holds | Yes, Lemma 6.20 |
| Giraudin ζ(2): 2^(−2^202) q^(−4.019378378939); (2 − ζ(2)) q^(−4.029888101019) | Holds | No |
| CMF ζ(3): 2^(−2^200) q^(−4.419648266699); (ζ(3) − 1) q^(−4.430269988006) | Holds if the B.4 divisor holds | Yes, Appendix B.4 |
| Rhin-Viola ζ(3), scale 51,100: 4.5138799733589 and 4.5138799720809 | Holds | No |
| 1, ln 2, ln 3, ln 7: 2^(−2^4336) H^(−32.343272197); 2^(−115686) H^(−32.370127906); ln(8/7) m^(−32.361637622) | Holds | No |
| 461 of 465 pure {2,7} domains excluded; Laurent forms 2061.647732 and 106.081624 | Holds | No |
| 7x+1: Span > 1.5591 (2,107 bits); α and Δ_h bounds | Holds | No |

Against the literature I could find, 4.6021 would beat Leibtag et al.'s 4.62675. If Lemma 6.20 fell, the fallback is the Giraudin row, 5.019378378939, now effective for every q.

**2. Recomputation**

Replay: 180/180 hashes; default run passes; `--full` passes once the compile flag below is supplied. The attached PDFs carry the same sections and numbers as the archive text (spot-checked).

**ζ(2) with two mates**
- **Identity:** Barnes row = (−1)^d (C_n/2) × native row, both coordinates, n = 1..44, including the factor 2 and the sign.
- **Mates:** U₁ × mate 1 and U₂ × mate 2 equal minus the direct row in both coordinates for n = 1..44. Both saddle values equal the direct one, −24.467842131930047.
- **Coincidence for all n:** caps at n = 1000 are 24.295237 and 21.785135, below 24.43. I validated both cost tables on exact per-pole data: 7,559 and 8,569 tests, no violation, every table row attained. My own sieve closes 45 ≤ n ≤ 999; n ≤ 44 is exact.
- **Bonus intervals:** gain is 1 exactly on (1/8, 2/13), (4/9, 5/11), (8/9, 12/13) across all 1,102 Farey-60 cells. Witnesses in all three: (n, p) = (69, 61), (106, 73), (184, 97), and (365, 149) with valuations (4, 2).
- **Lemma 6.20:** the statement at source is as cited. On my exact rows, 2,176 (n, p) tests of carry, shells and bonus: 0 violations.
- **Contour:** error 0.158 < 0.2; largest phase gap 2.1116 < 2.113; coefficient rate 38.168732909606.
- **Exponents:** bonus mass 0.072641288903 (claimed lower bound 0.072641288048); 3.6020509787531; loss 2^198.14; practical 3.609773094. The native divisor alone gives 3.6267444687, which is Leibtag et al.'s 4.62675. At 101 sampled n the true clearing cost peaks at 10.869236, under the 10.880 cap.

**Giraudin ζ(2)**
- **Coincidence:** rows n = 1..14 coincide exactly. My cruder sieve passes from n = 14 (margin 62) and fails only at 3 ≤ n ≤ 13, which the exact rows cover. For n ≥ 1000 the cost is 313.190859 against a decay of 325.4478.
- **Contour:** Re F* = −325.4478457713169; error 0.1127 < 0.12; largest gap of four phases 1.60107 < 1.61; rate 467.69408039946.
- **Arithmetic:** 265 intervals, mass 178.5681208534, τ = 4.019378378939, loss 2^201.84, practical 4.029888101019. Sampled cost peaks at 167.565532, under 167.75.
- **Source:** my limiting exponent, 5.0193783774691, equals the value printed in Giraudin's paper. That paper proves coincidence only for large n and is not effective; Round 16's all-n version checks out.

**ζ(3)**
- **Rows:** B.4 at source is as cited. Brute partial fractions equal the row formula. Exact residual over saddle prediction reaches 0.9971 at n = 40.
- **Contour:** Re F* = −47.35600268158954; error 0.1421 < 0.16; gaps at most 2.325858 < 2.326; rate 65.451536565865.
- **Divisor:** on my exact rows n = 1..40, 2,588 tests, 0 violations. The cells are the Farey-29 partition, with 14 shells and the two windows. Ideal mass 30.458547244029, consistent with the paper's bound 30.458547243805.
- **Exponents:** c = 26.541452789003; 4.419648266698; loss 2^199.05; practical 4.4302699880051. Sampled cost peaks at 26.562485, under 26.582.
- **Scale 51,100:** 7,869,445 events; components 397,446 and 1,033,364; D = 1523436.582596967; both exponents come out below the claims.

**Four-number form**
- **Sign test:** all 25 factors pass. Exactly one, of degree 2, has nonreal roots, and it passes too.
- **Rank and rows:** 71 stationary points. Rank 4 and clearing hold at n = 1..8 by a different integration method. Quadrature agrees to 528 and 527 digits.
- **Exponents:** U = −1.31064281099, G = 9.04720395822; all five (μ, K) rows reproduce; ν = 32.3616376219. The ψ offsets hold on my sieve to 2^29.
- **Other domains:** 465 domains, 461 excluded, the same four survivors. Both Laurent forms reproduce.

**7x+1**
- **Margins:** with my own stencil statistics, two-active table and DP, the 127 block prices equal all four stored tables. Margins 5,912,680, 161,768, 22,959 and 2,107 are identical.
- **Proofs:** the shared-dilation bound, the peeling loss and the covariance split are sound. The stated loss r(13r + 74) + (r − 1)u is generous.
- **Sparse and mean:** α = 0.0105073, 0.0093075, 0.0092921; Δ_h constants 0.0138682 and 0.0172356. All at or above the claims.

**3. Flags**

1. **Lemma 6.20 reaches further than the text suggests.** The n ≥ 1000 coincidence proof for the mates uses the Lemma 6.20 carry on the direct side. With two plain lcms the cap would be at least 26, above 24.44.
2. **Proof status at source.** Lemma 6.20 and B.4 defer their arithmetic to supplementary material. My exact-row tests found no violation, but tests are not a proof.
3. **Zudilin proves the two constructions coincide only for his own parameters.** So Round 16's coincidence proofs carry real weight. I checked them as above. The q-coincidence itself is Whipple's classical transformation, cited and not written out; it is exact at every n I computed.
4. **1.5591 needs the two-active refinement.** Without it the margin is −1,559 bits. The text calls it optional. 1.559 holds without it (19,258 bits). 1.5592 fails either way.
5. **Build bug.** `legacy/bridges/zeta_cf.cpp` is the Round 15 file and fails to compile under `--full` unless `-DHAS_MPFR_H` is added.
6. **Rounded constants.** The c printed in `cmf/proof.md` (26.541452790) gives 4.41964826696; the claimed digits need the code's unrounded c. Same pattern in `z3/proof.md`.
7. **Thin by design.** Re C > 1.28 (actual 1.2809) in the ζ(2) contour; sup |(log A)′| is 0.881 against 0.9 for ζ(3); 2,107 bits at 1.5591.
8. **Not done.** The 45 ≤ n ≤ 999 bridge relies on their analytic residual bound, which I did not re-derive line by line (it has about e^27 of slack against the saddle size). The practical meshes are sample-tested. The upstream GitHub cell table, Bondareva-Luchin-Salikhov, Luchin-Salikhov-Zolotukhina and Rosser-Schoenfeld were not fetched.

Sources:
- [Leibtag et al., New Directions in Irrationality, arXiv:2610.27799](https://arxiv.org/pdf/2610.27799)
- [Giraudin, arXiv:2610.02912](https://arxiv.org/pdf/2610.02912)
- [Zudilin, arXiv:1310.1526](https://arxiv.org/pdf/1310.1526)
- [Broadbent, Kadiri, Lumley, Ng, Wilk, arXiv:2002.11068](https://arxiv.org/pdf/2002.11068)
