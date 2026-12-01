**Rounds 12, 14 and 15: I found no mathematical error in any of them.** Every headline number reproduces from my own code. There is one build bug (Round 15), several margins that are thin by design, and a short list of things I only sampled or could not fetch.

**1. Verdict table**

| Round | Headline claim | Verdict |
|---|---|---|
| 12 | Telescoping dilation theorem; 5x+1 margins 303,842 bits (1.520) and 2,252 (1.525) | Pass |
| 12 | Three-time classical code, Span > 1.4300 (4,413 bits) | Pass |
| 12 | 4.097 arithmetic floor at S = 70 (dual margin 0.00074421) | Pass |
| 12 | \|q ln 2 − p\| > 2^(−2^195) q^(−2.574553903) and ≥ (1 − ln 2) q^(−2.575735) | Pass |
| 12 | (2,5) obstructions (4,360 triples, all-size Laurent) and the 14-factor form | Pass |
| 14 | d-node exactness, the (3,1,2;4) failure example, rank 4, Kummer saturation | Pass |
| 14 | Track A: 2^(−2^220) H^(−4.052931321135); 2^(−8725) H^(−4.05445); prefactors 4.054323765 / 4.054540717 | Pass (mesh sample-tested) |
| 14 | Appendix C prime number theorem bound | Pass |
| 14 | Track B: 2^(−255674909) H^(−14.513535245481); prefactors 14.518168733 / 14.519845190 | Pass |
| 14 | B = 2981 deletion delta, resonance theorem, pure-(2,5) continuum | Pass (last two sample-tested) |
| 14 | Classical Span > 1.435618 (369 bits) and 1.43555 (15,595) | Pass, flagged fragile |
| 14 | 5x+1 Span ≤ 1.52885 (143 bits) and 1.52865 (8,825) | Pass, flagged fragile |
| 14 | Δ_h > max(0.08501 + 0.12388v, 0.08428 + 0.12423v) | Pass, thin |
| 15 | Signed 3x ± 1 theorem: finite replay, tails, sparse defects, Δ_h | Pass |
| 15 | Effective ζ(2) and (2 − ζ(2)) q^(−4.445885) | Pass |
| 15 | Effective ζ(3) and (ζ(3) − 1) q^(−4.522242925) | Pass, thin (7e-11) |
| 15 | Giraudin's perturbed ζ(3): 4.513879984 at K = 2^215 | Pass (spot-check) |
| 15 | Five-endpoint form: 116.402333 and ln(8/7) m^(−117.636641) | Pass |
| 15 | 7x+1: finite certificate, tail to Span 1.182 (1,801,661 bits), quaternary bounds, controls | Pass (see J flag) |

**2. Recomputation log**

**Round 12** (71/71 hashes; `--full` reproduced all 25 transcripts)
- **5x+1:** stencil masses, per-step prices and both margins identical. Telescoping bound proved by hand and brute-forced. Fibre overhead 46,282 bits against J = 2^22.
- **Three-time code:** all 12 margins identical, minimum 4,413.
- **Floor:** witnesses replay to 0.00365252 (4.094) and 0.00074421 (4.097). 3,000 exact tests of the resultant inequality pass.
- **ln 2:** rows n = 1..10, rank 2, rates −9.616881947324 and 20.07025813724, mass 4.995102335818, exponent 2.57455390298, intercept 2^194.95. The archive's `two/ln2.md` already says "d − n"; I could not see p. 23 of the PDF. All 223,791 of their cover samples sit on the safe side of my own cover (mine 2.5754556).
- **(2,5):** 4,360 triples; only S = 18, 234, 342 can decay; floors 12.1265 / 17.0400 / 35.8767 and 52.407, all at least the claims. Laurent: exactly nine primitive triples, the listed exceptions, and the v < 100 cap argument is sound.
- **Four-number form:** all 14 (K, μ) rows identical.
- **Overflow:** in `psi_transition.cpp` every 64-bit quantity stays below 2^59 and every product below 2^57. Safe.
- **CF bridges** (own Arb + half-GCD): ln 2 to 2^(2^25), ln 5 to 2^(2^23), log₂5 to 2^(2^24).

**Round 14** (164/164; default and `--full` replays pass)
- **Exactness:** proof checked by hand. The criterion is right in 115 of 115 bare tests. The (3,1,2;4), n = 2, p = 11 example reproduces exactly. Rank 4 on [36,40,45,48] in 315 cases. Kummer: proof plus 1,751 random hits; witness v₁₀₀₉ = 4.
- **Track A:** mass 0.056623467805 from 91,068,324 cells; exponent 4.0529313207682; loss 2^219.09. (13,14,14;27) is the unique grid minimiser.
- **Source:** Broadbent et al. state 4.60e-14 for all x ≥ e^3000; with Table 8 that gives 2.45299e-12 for all x ≥ e^100, so K = 2^220 holds globally.
- **Appendix C:** read line by line. No gap.
- **Mesh:** tables and tail slopes reproduced; 124,356 sieve tests with 0 violations; K table identical (8725 at 4.05445); prefactors 4.054323764 / 4.054540717.
- **Track B:** degree 53, 52 maxima, μ = 14.51353524548, K = 255,674,909 exactly; 128 exact entries, rank 4; prefactors 14.518168732 / 14.51984519. B = 2981 saves 9.78625e-6.
- **Classical:** margins 15,595, 2,019, 2,541 and 369 identical.
- **5x+1:** 8,825 and 143 identical; my four price vectors equal the archive's exactly.
- **Δ_h split:** at v = 2.1, h̄ ≤ 1.795158 ≤ 9/5, which is what Round 11's 0.32 budget needs. The cut may sit anywhere in (2.05169, 2.13909].

**Round 15** (124/124; default replay passes, `--full` passes after the compile fix)
- **Signed:** brute force over all 750,000,000 odd starts ≤ 1.5e9 finds minima 1, 5, 17 only. Cap 212,968,215; 107 rows; 102 + 12 bands; rates 0.313286389 / 0.313353394; tail margins 369 and 15,595. Contraction, TV bound, sign flip and rotation side re-derived by hand. The signed order theorem is in Round 8 and its proof is sign-independent.
- **ζ(2):** orbit 120, chambers 13 and 8, rows n = 1..6, exponents 5.4412499867 / 5.4412425111, losses 2^89.18 / 2^198.18. Cover: 14,058 rows tested, 0 violations; the chain gives 4.445885.
- **ζ(3):** orbit 1,920, chambers 5 and 17, AM-GM bound −47.15472079639 (it equals the true maximum), 4.5138906336, practical 4.52224292493. Cover: 11,990 sampled n, maximum 29.829726 < 29.8385.
- **CF bridges:** ζ(2) and ζ(3), 31 slabs each to 2^(2^24).
- **Giraudin:** components 404,446 and 1,051,564 exactly; exponent 4.513879983784; modular rows n = 1..6 equal for both primes; the integrals agree to 22 digits by a different method.
- **Five-endpoint form:** rank 5 and clearing at n = 1..8; μ = 116.402332078 with K = 1,934,835,968; ν = 117.636640302.
- **7x+1:** finite certificate reproduced (caps 618 / 9,893 / 97,871,449, 4 survivors, 40 starts). 50 of 50 long CF rows verified with my own witnesses. My 127 block prices equal both tables; 5,790,297 and 1,801,661 bits. Quaternary constants and controls reproduce.

**3. Flags**

- **Bug (build, not mathematics):** Round 15 `bridges/zeta_cf.cpp` does not compile when the MPFR header is installed, because nothing defines `HAS_MPFR_H`. `--full` stops there. With `-DHAS_MPFR_H` it passes.
- **Fragile margins, Round 14:** the 369 bits at 1.435618 need both the complete-block join (−3,469 without it) and the Round 14 exponent (−15,697 with Round 13's). The 143 bits at 1.52885 need the join (−20,766 without). Δ_h slacks are about 1e-5 bits per site, with tail margins of 16 and 21 bits.
- **Fragile margins, Round 15:** the ζ(3) practical exponent has 7e-11 to spare. The five-endpoint content sums exceed their targets by a few 1e-9 (exact rationals, so true).
- **J = 2^24:** the Round 15 7x+1 tail fails with `width_tail.py`'s default J = 2^22. `check7.py` sets 2^24, which matches the proof text.
- **Integer overflow:** none found.
- **Sample-tested, not exhaustively re-derived:** Round 12 ln 2 cover, Round 14 mesh, resonance law and pure-(2,5) continuum, Round 15 prime covers, and the bare [54,56,63,64] obstruction (smallest value I found is 0.5753 against the claimed 0.400).
- **Citations:** Broadbent et al. checked at source. Not fetched: Rosser-Schoenfeld (3.36) (its 1.4262 agrees with my sieve, 1.42619), Büthe, Rhin-Viola.
- **PDFs:** the Round 12, 14 and 15 PDFs were not attached, so I audited the archive proof files and TeX.
- **Request typo:** the Round 14 witness is N = 100899999999840 in the archive; the request has an extra digit.

Sources:
- [Broadbent, Kadiri, Lumley, Ng, Wilk, arXiv:2002.11068](https://arxiv.org/pdf/2002.11068)
