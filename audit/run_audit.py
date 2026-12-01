#!/usr/bin/env python3
"""Run the quick set of the independent audit programs.

    python3 audit/run_audit.py            run the quick set (about ten minutes on one core)
    python3 audit/run_audit.py --list     list the programs and what each one recomputes
    python3 audit/run_audit.py --only pi  run the programs whose name contains the given text

The audit programs were written by the auditing system separately from the certificate programs.
They read files under certificates/ as data only and never import from them.  A program passes
here if it exits with status zero and its output contains the strings listed for it, which are the
values the original audit reported.  The long programs (prime covers, full-height bridges, the
literal blocks beyond the first) are not started here; audit/README.md gives their command lines
and audit/logs/ holds the output of the original runs.  Needs mpmath, sympy, numpy and python-flint.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
CERT = HERE.parent / "certificates"
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONHASHSEED": "0"}
ENV.pop("PYTHONOPTIMIZE", None)


def R(n):
    return str(CERT / f"round{n}")


# (program, arguments, strings that must occur in the output, what is recomputed)
QUICK = [
    ("r12_ln2.py", [], ["F/E = 2.57455390298", "certified lower bound 4.995102335109", "< 2^195"],
     "Theorem 1.2: rows, rank, both rates, deletion mass, exponent and intercept for ln 2"),
    ("r12_three.py", [R(12)], ["delta 1/3000000: exponent 4.1100379179 (claimed 4.110037919) ok"],
     "Theorem 4.3 (upper end): base rates and exponents of the full-lcm profiles"),
    ("r12_floor.py", [R(12)], ["margin (7) = 0.00074421", "3000 random exact tests at p = 2,3,5,7 passed"],
     "Theorem 4.3: replay of both dual witnesses and exact tests of the resultant inequalities"),
    ("r12_census.py", [R(12)], ["4360 (claimed 4,360)", "(claimed 3)"],
     "Section 4.4: census of the reflected (2,5) triples and the analytic floors"),
    ("r12_laurent.py", [], ["9 (claimed nine)", "rank-one (dependent) rows removed: [(1, 2, 4), (16, 20, 25)]"],
     "Theorem 4.4 (i): classification of the Laurent triples at every size"),
    ("r12_fourform.py", [R(12)], ["headline: K = 1,144,861 <= 1,145,000 and 14.54371009 <= 14.544: True"],
     "Remark 3.2: the earlier four-number form, all rows of constants"),
    ("pi13.py", [], ["1 + G/E = 7.101862832356351148182", "2^12302.48182 < 2^12305"],
     "Theorem 1.1: contour bounds, the 2,784 cells, exponent and intercept"),
    ("pi_exact.py", [], ["Cartier endpoint formula mod p holds in all 1890"],
     "Theorem 1.1: exact small-index arithmetic and the support test"),
    ("perturb13.py", [], ["minimum over vertices: 928/3095 at (alpha, beta) = (-1/5, -2/5)", "no root"],
     "Section 4.5: the first-order obstruction at Bai's parameters"),
    ("blocks13.py", ["1"], ["block 1: prime tests 919, joint deletions 150 (claimed (919, 150)), "
                            "removable but missed by the support test 0, support test wrong 0"],
     "Theorem 1.1: the first literal block against true denominators"),
    ("logdel_rates.py", [], ["B=27: mass lower 0.05662277126232", "loss bits 220 (< 2^220: True)"],
     "Theorem 1.3: rates, prime masses, exponents and losses of the three-moment forms"),
    ("obstruct13.py", [R(13)], ["theorem holds at every tested n = 2^t at or above its threshold: True"],
     "Sections 4.3 and 4.5: floor at every degree, the direct floor, Mellin denominators"),
    ("r14_exact.py", [], ["criterion 2pE < -3 equals true removability in 115",
                          "N mod 1009 = 849 (claimed 849); v_1009 of lcm(1..N) = 4 (claimed 4)"],
     "Theorem 4.1 and Proposition 4.2: exactness criterion, the p = 11 example, rank four, the binomial divisor"),
    ("r14_four.py", [R(14)], ["K = 502743 (claimed 502743) ok", "rank 4 at every n"],
     "Theorems 1.4 and 1.6: rates, exponents, losses and exact rows of the four-number form"),
    ("r14_trackb_misc.py", [R(14)], ["saving 9.78625e-6 (claimed > 9.78624e-6)", "residual degree 2670 (claimed 2670)"],
     "Sections 4.2 and 4.4: the B = 2981 profile, the resonance law, sampling of Theorem 4.4 (ii)"),
    ("r15_prime7.py", [], ["certified lower bound 0.400  no counterexample"],
     "Section 4.5: adversarial sampling of the bare profiles for the prime 7"),
    ("r16_pure_rows.py", [R(16)], ["n=8:", "determinant nonzero (rank 4): True"],
     "Theorem 1.5: exact rows n = 3..8, clearing and rank four, by a different integration method"),
    ("r16_pure_quad.py", [R(16)], ["to 528 digits", "sum of absolute entries of the inverse 59 (claimed 59)"],
     "Theorem 1.5: rows n = 1, 2 against quadrature"),
    ("r16_capacity.py", [], ["465 (claimed 465)", "domains with value > 1.79: 461 (claimed 461)"],
     "Section 4.5: the reflected domains containing only ln 2 and ln 7"),
    ("r16_psi.py", [], ["max of [psi(x) - theta(x)]/sqrt(x) at prime powers: 1.42619"],
     "Section 2.3 and Theorem 1.5: the offsets of psi on an independent sieve to 2^29"),
    ("cfbridge.py", ["2097152", "ln2"], ["contiguous 2^64 -> 2^2097152"],
     "Lemma 2.2: independent bridge for ln 2, here only to 2^(2^21)"),
    ("cfbridge.py", ["2097152", "log27"], ["contiguous 2^64 -> 2^2097152"],
     "Lemma 2.2: independent bridge for log_2 7, here only to 2^(2^21)"),
    ("cfbridge.py", ["2097152", "pi"], ["contiguous 2^64 -> 2^2097152"],
     "Lemma 2.2: independent bridge for pi, here only to 2^(2^21)"),
    ("statement_constants.py", [], ["ALL 22 STATEMENTS MATCH"],
     "every constant of the theorems as printed in tex/paper.tex against the reference transcripts"),
]


def label(prog, args):
    shown = [a if not a.startswith(str(CERT)) else "certificates/" + Path(a).name for a in args]
    return " ".join([prog] + shown)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--only", metavar="TEXT", action="append")
    ap.add_argument("--verbose", action="store_true")
    opts = ap.parse_args()
    if not __debug__:
        raise SystemExit("run without -O: the audit programs use assertions")
    chosen = [q for q in QUICK if not opts.only or any(t in label(q[0], q[1]) for t in opts.only)]
    if opts.list:
        for prog, args, _, what in chosen:
            print(f"{label(prog, args):44s} {what}")
        return
    failed = []
    start = time.time()
    for prog, args, expect, what in chosen:
        t0 = time.time()
        r = subprocess.run([sys.executable, prog, *args], cwd=HERE, env=ENV,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        missing = [s for s in expect if s not in r.stdout]
        ok = r.returncode == 0 and not missing
        print(f"{'PASS' if ok else 'FAIL'}  {label(prog, args):44s} {time.time() - t0:7.1f} s   {what}", flush=True)
        if opts.verbose or not ok:
            print(r.stdout[-5000:])
            if r.returncode:
                print(f"[exit status {r.returncode}]")
            if missing:
                print(f"[missing expected output: {missing}]")
        if not ok:
            failed.append(label(prog, args))
    if failed:
        raise SystemExit(f"FAILED: {failed}")
    print(f"All {len(chosen)} audit programs passed ({time.time() - start:.0f} s).")


if __name__ == "__main__":
    main()
