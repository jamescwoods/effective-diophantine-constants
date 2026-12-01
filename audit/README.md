# Independent audit programs

These programs were written by the auditing system (Claude Fable 5.2) during the audits of Rounds 12 to 16, separately from the certificate programs in `certificates/`. They recompute the claims with their own code. Files under `certificates/` are read as data only (profiles, tables, sample lists) and nothing is imported from them. Comments in the first person are the auditor's. "Claimed" in the output means the value stated by the round under audit.

The programs are research code, kept as they were run, apart from the removal of machine-specific paths. They are not part of any proof. `AUDIT.md` in the repository root says what the audit covered.

## Running

```
python3 audit/run_audit.py            # quick set, about ten minutes on one core
python3 audit/run_audit.py --list     # what each program recomputes
python3 audit/statement_constants.py  # constants of the paper against the reference transcripts
```

Requirements: Python 3.10 or later with `mpmath`, `sympy`, `numpy` and `python-flint`. `r16_psi.py` and the prime covers need about 1 GB of memory.

A program in the quick set passes if it exits with status zero and prints the values recorded for it in `run_audit.py`.

## Quick set

| Program | Recomputes |
|---|---|
| `r12_ln2.py` | Theorem 1.2: rows n = 1..10, rank, both rates, deletion mass, exponent and intercept |
| `r12_three.py DIR12` | Theorem 4.3, upper end: base rates and the twelve exponents of the full-lcm profiles |
| `r12_floor.py DIR12` | Theorem 4.3: both dual witnesses; 3,000 exact tests of the resultant inequalities |
| `r12_census.py DIR12` | Section 4.4: the 4,360 reflected triples and the analytic floors |
| `r12_laurent.py` | Theorem 4.4 (i): the nine primitive Laurent triples and the four exceptions |
| `r12_fourform.py DIR12` | Remark 3.2: all rows of the earlier four-number form |
| `pi13.py` | Theorem 1.1: contours, 2,784 cells, exponent, intercept |
| `pi_exact.py` | Theorem 1.1: exact small-index arithmetic, support test, endpoint formula mod p |
| `perturb13.py` | Section 4.5: the obstruction at Bai's parameters (minimum 928/3095) |
| `blocks13.py 1` | Theorem 1.1: literal block 1 against true denominators (150 deletions in 919 tests) |
| `logdel_rates.py` | Theorem 1.3: rates, masses, exponents and losses for B = 23, 25, 27 |
| `obstruct13.py DIR13` | Sections 4.3 and 4.5: floors and Mellin denominators |
| `r14_exact.py` | Theorem 4.1, Proposition 4.2: criterion, the p = 11 example, rank four, the binomial divisor |
| `r14_four.py DIR14` | Theorems 1.4 and 1.6: the 22-factor profile |
| `r14_trackb_misc.py DIR14` | Sections 4.2 and 4.4: B = 2981, resonance, sampling of the continuum statement |
| `r15_prime7.py` | Section 4.5: sampling of the bare profiles for the prime 7 |
| `r16_pure_rows.py DIR16`, `r16_pure_quad.py DIR16` | Theorem 1.5: exact rows n = 1..8, clearing, rank, quadrature |
| `r16_capacity.py` | Section 4.5: 465 domains, 461 excluded |
| `r16_psi.py` | Section 2.3: offsets of ψ on an independent sieve to 2^29; the constant 1.42619 |
| `cfbridge.py TOP TARGET` | Lemma 2.2: \|qx − p\| > 1/(2q^(5/2)) for 2 ≤ q ≤ 2^TOP (run here with TOP = 2^21) |

`DIRnn` is `certificates/roundnn`. `myhgcd.py` is the half-GCD used by `cfbridge.py`, `pibridge13.py` and `bigq.py`.

## Long programs (not started by the runner)

| Command | Recomputes | Recorded time | Log |
|---|---|---|---|
| `cfbridge.py 67108864 pi` (or `pibridge13.py`) | bridge for π to 2^(2^26), 35 bands | 198 s | `logs/round13/pibridge13.out` |
| `cfbridge.py 33554432 ln2` | bridge for ln 2 to 2^(2^25) | 244 s | `logs/round12/cf_ln2.out` |
| `cfbridge.py 16777216 ln3` | bridge for ln 3 to 2^(2^24) | 57 s | `logs/round13/cfbridge_ln3.out` |
| `cfbridge.py 33554432 log23` | bridge for log₂ 3 to 2^(2^25) | 167 s | `logs/round13/cfbridge_log23.out` |
| `cfbridge.py 8388608 ln5` | bridge for ln 5 to 2^(2^23) | 85 s | `logs/round12/cf_ln5.out` |
| `cfbridge.py 16777216 log25` | bridge for log₂ 5 to 2^(2^24) | 213 s | `logs/round12/cf_log25.out` |
| `cfbridge.py 16777216 log27` | bridge for log₂ 7 to 2^(2^24) | not recorded | `logs/round15/cf_log27.out` |
| `mpfr_pi.py 67108864` | floor(2^B π) from MPFR, for comparison with Arb | 63 s | `logs/round13/mpfr_pi.out` |
| `picover13.py zz` | independent prime cover for the π prefactor bound, one schedule | 183 s | `logs/round13/picover_zz.out` |
| `picover13.py both` | the same with two schedules | 757 s | `logs/round13/picover_both.out` |
| `r12_ln2cover.py [DUMP]` | independent prime cover for the ln 2 prefactor bound | not recorded | values in `logs/reports/R12_14_15_REPORT.md` |
| `blocks13.py 1 2 3`, `blocks13b.py 4 5 6 7 8` | literal blocks 1 to 8 of the π construction | 553 s for block 1 in full; 5,936 s and 6,493 s for the two batches | `logs/round13/blocks13_*.out` |
| `logdel13.py` | exact rows, deletion tests and quadrature for the three-moment forms | 202 s | `logs/round13/logdel13.out` |
| `r14_tracka.py` | the reflected profile: 91,068,324 cells, exponent 4.0529313207682 | not recorded | values in the report |
| `r14_grid.py` | the grid of endpoint-only profiles | not recorded | values in the report |
| `r14_mesh.py DIR` | the height mesh against an independent sieve | 153 s | `logs/round14/r14_mesh.out` |
| `r16_pure.py DIR16` | Theorem 1.5: sign test, 71 stationary points, all rows of constants | not recorded (more than 150 s) | `logs/round16/r16_pure.out` |
| `r16_four.py DIR16` | Proposition 1.7: both Laurent forms | 138 s | `logs/round16/r16_four.out` |
| `bigq.py` | locates one very large partial quotient of ln 3 met by the bridge | 84 s | values in the report |

The recorded times are those printed in the logs of the original runs, on a two-core machine. `r14_mesh.py` takes a directory that holds the mesh files produced by the first two steps of the check `ln23/height-cover` (`mesh_data.py`, then the compiled `mesh.cpp`). `r12_ln2cover.py` compares with a dump of the samples of `round12/root/prime_sweep.py` when one is given.

## Logs

`logs/round12` to `logs/round16` hold the outputs of the long runs of the original audits. `logs/reports/` holds the three audit reports as delivered. The reports also cover material of the same rounds that is outside this repository (integer cycles of qx + 1, and ζ(2), ζ(3)).

## Other files

- `statement_constants.py`: checks every constant of the theorems, as printed in `tex/paper.tex`, against the reference transcript or note named for it.
- `make_provenance.py`: compares `certificates/` with the extracted archives and writes `PROVENANCE.tsv`.
