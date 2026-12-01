# Independent audit record

This file records what the independent audit of this work checked, what it did not check, which flags it raised, and how each flag is handled in this release. The audit was carried out by Claude Fable 5.2 (Anthropic; sessions configured as `claude-fable-5-2`), an AI system that did not produce the proofs or the certificates. It is not a formal verification, and no human mathematician has checked the proofs.

## 1. What was audited

The proofs and certificates were produced by GPT-6.2 Astra (OpenAI) in five rounds and audited round by round.

| Round | Material | SHA-256 |
|---|---|---|
| 12 | `Round_12_Verification.zip` | `08842f44cd41a9f48ee272f9b9469b41e888116c7a82234e564479eebc951397` |
| 13 | `Round_13_Verification.zip` | `cb90b51b9a800ad2923f307f27e8c81a0503d951de629310d73fa922c318b478` |
| 13 | `Round_13_Logarithmic_Forms_and_Pi.pdf` | `09931dbc3c172dce818be60b078f865c38b69b6c62760f1e86ddf673afb4f248` |
| 13 | `Round_13_Proof_Appendix.pdf` | `5b9d97bc105aa2ed7d3a3fe3f364f4ccf1d0f1486b3330d82a89e11efacb5c74` |
| 14 | `Round_14_Verification.zip` | `99b75b9b9e7689259311550afc6fe3c8b0ee74466af387294d82ed06f9f73ac6` |
| 15 | `Round_15_Verification.zip` | `d0f7d125ff2b12383b17572184abc5b7cf6e2f9ec64efa8a319b76d02268172e` |
| 16 | `Round_16_Verification.zip` | `1b870427559da3040acd4645901d3937a92733e56f03e537090144971084d574` |
| 16 | `Round_16_Logarithmic_Forms_and_Zeta.pdf` | `7c042e0d81b3d9a16c276d6cb98af30dc2b7b4f6dfc8d55fc653335049744eb3` |
| 16 | `Round_16_Proof_Appendix.pdf` | `b4851c8300e6ac04869fd27951f11afee526cd17c4541bf36f5490d7c784cc9a` |

The rounds also contained material on integer cycles of the maps qx + 1 and on ζ(2) and ζ(3). That material is not part of this release; the ζ results were superseded and are in the companion repository `effective-zeta2-zeta3`. For Rounds 12, 14 and 15 no PDF was supplied, and the audit read the proof files and TeX sources inside the archives.

What each round contributed to this paper:

- Round 12: ln 2 (Theorem 1.2); the full-lcm forms in 1, ln 2, ln 3 and the floor 4.097 at degree ratio 3/2 (Theorem 4.3); the obstructions for (2,5)-smooth endpoints (Theorem 4.4 (i)); an earlier four-number form.
- Round 13: π (Theorem 1.1); the first three-moment forms with a common prime deletion; the floor at every degree; Mellin and reciprocal constructions for ln 3.
- Round 14: the final forms in 1, ln 2, ln 3 and in 1, ln 2, ln 3, ln 5 (Theorems 1.3, 1.4, 1.6); the exactness criterion (Theorem 4.1); the binomial divisor (Proposition 4.2); the continuum statement for the four exceptional triples (Theorem 4.4 (ii)).
- Round 15: the join that makes the prime estimate of Section 2.3 valid for all large arguments; limits for the prime 7.
- Round 16: the form in 1, ln 2, ln 3, ln 7 (Theorems 1.5, 1.6) and the five-number form (Proposition 1.7).

## 2. Method

For every claim the audit (a) read the proof, (b) replayed the supplied verifier on a copy after checking the archive hashes and scanning the code, and (c) recomputed the claim with separately written code, reading the supplied tables as data only. The audit programs are in `audit/`, with the reports as they were delivered in `audit/logs/reports/`.

## 3. Verdicts

- **Round 12: pass.** No mathematical error found; every headline number reproduced.
- **Round 13: pass.** No error found. One citation was cited too narrowly (flag F-1 below).
- **Round 14: pass.** Mesh sample-tested; two results sample-tested (section 9).
- **Round 15: pass** for the parts used here.
- **Round 16: pass** for the parts used here. The conditional status reported for ζ(2) and ζ(3) in that round concerns material outside this paper.

## 4. Independent recomputation

**π (Round 13).** The rank argument was checked by hand, and on 1,053 exact triples (rank) and 630 (clearing); both valuation claims hold on 16,908 pole coefficients with zero slack. Stationary counts by exact root counting; suprema −1.174543941310025108 and 3.331943986178299338, inside the claimed bounds. 2,784 cells; 1 + G/E = 7.1018628323563511 ≤ 7.101862832356352; intercept 2^12302.5 < 2^12305. Bai's value was read at the source (7.1018628323563507957…), and an independent limit agrees. Bridge: Arb and MPFR agree on all 134,218,754 bits of π; 35 bands certified with a separately written half-GCD. Cover: an independent two-schedule cover gives 7.1038044 ≤ 7.1041055, and all 1,363,344 supplied sample bounds sit on the safe side of it; tail 6.103838709 ≤ 6.10383871. Literal blocks 1 to 8: 150, 290, 409, 525, 644, 755, 866 and 987 joint deletions out of 919, 1,710, 2,463, 3,184, 3,893, 4,587, 5,271 and 5,957 prime tests, every count equal to the claim; the support test never missed a removable prime and never admitted a wrong one. Perturbation statement: L(0,0,1) = 223/743, minimum 928/3095, 12 ray slopes, 120 random directions.

**ln 2 (Round 12).** Rows n = 1..10, rank 2, rates −9.616881947324 and 20.07025813724, mass 4.995102335818, exponent 2.57455390298, intercept 2^194.95. An independent cover gives 2.5754556; all 223,791 supplied samples sit on its safe side. Independent bridge to 2^(2^25) in 33 bands.

**1, ln 2, ln 3 (Rounds 13 and 14).** Round 13: the multiplier clears all 72 exact rows (B = 23, 25, 27; n = 1..8; j = 0..2); the deletion test on 50,931 pairs (n, p) with n ≤ 400; 45,294 Cartier coefficients where p² divides the lcm; chambers; rank 3 at n = 1..8; 36 quadratures to more than 100 digits; all nine table rows. Round 14: mass 0.056623467805 from 91,068,324 cells; exponent 4.0529313207682; loss 2^219.09; (13,14,14;27) is the unique grid minimiser. Mesh: tables and tail slopes reproduced; 124,356 sieve tests without violation; identical table of pairs (8725 at 4.05445); prefactor exponents 4.054323764 and 4.054540717. Independent bridges: ln 3 in 31 bands to 2^(2^24), log₂ 3 in 33 bands to 2^(2^25).

**1, ln 2, ln 3, ln 5 (Round 14).** Degree 53, 52 maxima, μ = 14.51353524548, K = 255,674,909 exactly; 128 exact entries, rank 4; prefactor exponents 14.518168732 and 14.51984519; the B = 2981 profile saves 9.78625e-6. Independent bridges: ln 5 in 30 bands to 2^(2^23), log₂ 5 in 31 bands to 2^(2^24). Round 12 form: all 14 rows of (K, μ) identical.

**1, ln 2, ln 3, ln 7 and five numbers (Round 16).** All 25 factors pass the sign test; exactly one, of degree 2, has nonreal roots. 71 stationary points. Rank 4 and clearing at n = 1..8 by a different integration method; quadrature agrees to 528 and 527 digits. U = −1.31064281099, G = 9.04720395822; all five rows of (μ, K) reproduce; ν = 32.3616376219. The ψ offsets hold on an independent sieve to 2^29. Laurent forms: 19 factors, 43 real roots, rank 5 and clearing at n = 1..8, μ = 106.081623965 with K = 1,764,774,142 and 106.447860753 with K = 216,035. Domains: 465, of which 461 are excluded, with the same four survivors.

**Obstructions.** Exactness (Theorem 4.1): proof checked by hand; the criterion is right in 115 of 115 bare tests against true denominators; the (3,1,2;4), n = 2, p = 11 example reproduces exactly; rank 4 on [36,40,45,48] in 315 cases. Binomial divisor (Proposition 4.2): proof checked by hand, 1,751 random instances; witness v₁₀₀₉ = 4. Floor (Theorem 4.3): witnesses replayed to margins 0.00365252 (4.094) and 0.00074421 (4.097); 3,000 exact tests of the resultant inequality; the all-degree version with margins 4.28970474, 0.00074421, 0.47449815. Full-lcm forms: base rates and all 12 exponents (4.110542197 to 4.110037083). (2,5): 4,360 reflected triples, of which only S = 18, 234, 342 can decay, with floors 12.1265, 17.0400, 35.8767 and 52.407, all at least the claims; exactly nine primitive Laurent triples and the listed exceptions. Floor 4.235 on [1,3]: margin 5.636e-5. Mellin denominator on 10 profiles. Reciprocal 6.915: budgets reproduced. Prime 7: no counterexample in sampling.

**Sources.** Broadbent, Kadiri, Lumley, Ng and Wilk were read at the source in every round. On 30 November 2026 the range of each table was read again: Table 8 is stated on intervals [e^b, e^b′] and ends at e^26000; Table 14 gives (1 − m₀)x < θ(x) < (1 + M₀)x for all x > X₀, with 2.4530e-12 at ln X₀ = 100, 4.5997e-14 and 4.5998e-14 at 3000, and 3.7849e-29 and 3.7850e-29 at 10000; the introduction states 4.60e-14 for all x ≥ e^3000; Corollaries 2.1 and 15.1 are as cited. Bai (arXiv:2609.11276v2), Liu, Jiang and Zhang (arXiv:2610.10192) and the table of Tao et al. were read on the same day. The three articles of the Bryansk group were opened on the same day in the Russian originals, through an automated reader and not by a reader of Russian: Bondareva, Luchin and Salikhov (2018), Theorem 1 (p. 18), states the exponent 4.116201 for H > H₀ with H₀ not specified, Corollary 1 states μ(ln 3) ≤ 5.116201, and the eight polynomials are listed in Section 2 (p. 20) before equation (7); Luchin, Salikhov and Zolotukhina (2019), Theorem 1 (p. 228), states 14.5640221 with the nodes 36, 40, 45, 48, and Theorem 2 states 135.898431 with the nodes 56, 60, 63, 70, 72, both for H ≥ H₀ with H₀ not specified; Bondareva, Luchin and Salikhov (2020), Theorem 1 (p. 366), states 35.00999… with d = 3315. Rosser and Schoenfeld (1962) was not opened. Of arXiv:2611.30820 (G. V. Chudnovsky, submitted 23 November 2026) the abstract page was read on the same day, and of the OpenAI preprint on π only its entry in the table of Tao et al.

## 5. Flags and their resolution

| Flag | Round | Resolution in this release |
|---|---|---|
| F-1. Table 8 of Broadbent et al. is stated on intervals and ends at e^26000, but the theorems need every larger x. | 13 | Section 2.3 of the paper states the estimates needed and their sources: Table 8 joined with the global statement at e^3000 (note `round15/notes/prime_join.md`), and Table 14 for θ. For π, Table 8 on [e^8000, e^10000] and Table 14 beyond. No constant changes. |
| F-2. The exponent 4.052931321135 was first stated with the prefactor 2^(−2^(2^438)), or with 2^(−2^220) only for log₂ H ≤ 2^37000. | 14 | With the join of F-1 the prefactor 2^(−2^220) holds at every height (Theorem 1.3). The far-tail prime estimate is kept as a note and is no longer needed for that theorem. |
| F-3. Texts of Rounds 9 and 11, which are not part of this release, cite equation (7) of Bondareva, Luchin and Salikhov (2018) for the list of their polynomials. | 9, 11 | Read at the source on 30 November 2026: the polynomials are listed in Section 2 (p. 20), in the sentence before equation (7), and (7) displays products of them. The paper cites Theorem 1, Corollary 1 and Section 2. No note in this release cites equation (7). |
| F-4. The printed Round 12 text had "dn" for the degree bound "d − n" in the ln 2 proof. | 12 | The file `round12/two/ln2.md` reads "d − n"; nothing to change. |
| F-5. The cubic in the request for the Round 13 audit had a sign different from the files. | 13 | The files are right: 3715y³ − 232119y² − 928475y − 1160625 has no root mod 13. Nothing to change. |
| F-6. "1,115 crossings" is 1,113 interior plus 2 coincident; the restriction p² > 3N + 10 in one proof is unnecessary. | 13 | Cosmetic; the notes are unchanged. |
| F-7. Rosser and Schoenfeld (3.36) was not opened. | 12 to 16 | Unchanged. Its constant 1.4262 agrees with a sieve (supremum 1.42619 at x = 361). |
| F-8. A continued-fraction program of Rounds 15 and 16 (`zeta_cf.cpp`) fails to build when the MPFR header is installed, because nothing defines `HAS_MPFR_H`. | 15, 16 | That program is not part of this release. `verify.py` defines `HAS_MPFR_H` exactly when `mpfr.h` is present for every bridge it builds, and `--cf-fallback` certifies the same ranges with `audit/cfbridge.py`. |
| F-9. Thin margins: the content sums of some profiles exceed their targets by a few 1e-9 (exact rationals). | 14, 16 | By design; exact. |
| F-10. Until this release the benchmark values of Bondareva, Luchin and Salikhov (2018, 2020) and of Luchin, Salikhov and Zolotukhina (2019) had not been read at the source. Of the preprint arXiv:2611.30820 only the abstract was read. | all | The benchmark values were checked on 30 November 2026 (section 4, Sources). The paper quotes the statement of the preprint from its abstract (Section 1.3) and says so (Section 5). |

## 6. Differences from the audited archives

`PROVENANCE.tsv` lists every file under `certificates/` with its SHA-256 and its status. All 277 files are byte-identical to the files at the same paths in the audited archives (47, 67, 99, 22 and 42 files from Rounds 12 to 16). No certificate file was edited. The 362 archive files that were not carried over are listed at the end of the table.

Not carried over: the cycle material (`pay/`, `payoff/`, `collatz/`, `signed/`, `signedtail/`, `sevencycles/`, `cycles/`), the ζ material, the numerical search and discovery scripts, the archive-level README, hash and runner files, the TeX of the round notes, the Round 15 five-endpoint form, which Round 16 superseded, and the Round 12 bridge transcripts for 3 and 5, which are identical to those of Round 14.

New in this release: `paper.pdf`, `appendix.pdf` and their sources, `verify.py`, `README.md`, this file, `PROVENANCE.tsv`, the `audit/` directory, the licence files, `.zenodo.json` and `.gitattributes`.

The appendix is produced from the proof notes by `tex/make_appendix.py`. It makes seven typesetting-only substitutions in three notes before conversion (a space after an opening dollar sign in five formulas, a stray backslash, and a file name set as mathematics). Many formulas in the notes are written in running text, such as `2^(2^437)`; `tex/mdsafe.py` keeps the Markdown reader from taking their carets, underscores and asterisks as superscript and emphasis marks, so these characters are printed as written. The phrases set in italics are those between single asterisks in the notes, listed in `tex/notes_emphasis.txt`. Each converted note is checked against its source: same mathematics, same code, and the same letters, digits and symbols. The files in `certificates/` are not changed.

## 7. Checks added during consolidation

- `verify.py` runs every certificate program used by the paper in one place and compares its output with the reference transcript of the audited archive.
- `audit/statement_constants.py` checks that every constant of Theorems 1.1 to 1.6, Proposition 1.7 and Section 4, as printed in the paper, occurs in the reference transcript or note named for it.
- The source check of the prime-number tables described at the end of section 4.

## 8. Runs made on this repository

All runs were made on 30 November 2026 on a two-core x86-64 Linux machine with Python 3.13.18, g++ 13.3.0, GMP, MPFR, mpmath 1.4.1, sympy 1.14.0, numpy 2.5.3, scipy 1.18.1 and python-flint 0.9.0, on a fresh extraction of the release zip.

- `python3 verify.py --full --jobs 2`: 81 of 81 checks passed, with `SHA256SUMS` verified before and after.
- `python3 verify.py --full --cf-fallback --only cf`: the seven continued-fraction ranges (π, ln 2, ln 3, log₂ 3, ln 5, log₂ 5, log₂ 7) certified a second time by `audit/cfbridge.py`.
- `python3 audit/run_audit.py`: 24 of 24 programs passed, including `statement_constants.py` (22 statements).

The default run (`python3 verify.py`, 66 checks) is a subset of the full run.

## 9. Limits of this record

- The audit is not a formal verification and was carried out by an AI system.
- Sample-tested, not rebuilt independently: the finite prime covers for ln 2 and π beyond the comparison described; the height mesh of Round 14; the resonance law; the subdivision behind Theorem 4.4 (ii) (random and local search found minima 0.860, 0.698, 0.1787 and 0.1598 on the four triples, none below 0.12); the screens for the prime 7.
- The numerical searches that selected the profiles were not audited. They are not part of any proof: the selected tables are frozen and certified exactly.
- The paper and the arrangement of the appendix were written by the auditing system from the audited material. The constants of the theorems were checked against the transcripts by program (section 7), but the text has not been checked by a party independent of its author.
- Benchmarks from the literature are quoted for comparison only; see flag F-10.

## 10. Running the audit programs

```
python3 audit/run_audit.py          # quick set
python3 audit/run_audit.py --list   # what each program checks
```

`audit/README.md` describes every program, including the long ones that the runner does not start, and the logs of the original audit runs.
