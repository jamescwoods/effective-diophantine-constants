#!/usr/bin/env python3
"""Check that the constants printed in the paper occur in the reference transcripts and notes.

    python3 audit/statement_constants.py

For each statement of the paper this program names a file under certificates/ and the strings that
must occur in it.  The reference transcripts are compared with fresh program output by verify.py, so
the two together tie every printed constant to a program run.  The second part reads tex/paper.tex and
checks that each constant listed here is printed there in the same digits.  Standard library only.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / "certificates"

# (statement, file under certificates/, strings that must occur in the file, strings that must occur in paper.tex)
ROWS = [
    ("Theorem 1.1, all denominators", "round13/piprime/prime_windows.out",
     ["all-q exponent in irrationality convention: 7.101862832356352; prefactor 2^(-2^12305)",
      "rational cells: 2784", "21590049791046529", "53999381919888013"],
     ["2^{-2^{12305}}\\,q^{-6.101862832356352}", "\\mu(\\pi)\\le7.101862832356352", "2{,}784", "0.21590049791046529",
      "0.53999381919888013"]),
    ("Theorem 1.1, best prefactor", "round13/bridge/mix2.out",
     ["sample count 1363344", "max linear exponent *1e7 61041055"], ["(\\pi-3)\\,q^{-6.1041055}"]),
    ("Theorem 1.1, tail", "round13/bridge/tail13.out", ["ceil(1e8*nu)= 610383871"], []),
    ("Theorem 1.2, all denominators", "round12/two/verify_two.out",
     ["Finite prime interval mass/n > 4.995102335109", "2.574553902980"],
     ["2^{-2^{195}}\\,q^{-2.574553903}", "4.99510233510"]),
    ("Theorem 1.2, best prefactor", "round12/root/sweep5.log",
     ["sample count 223791", "max linear exponent *1e7 25757345"], ["(1-\\ln2)\\,q^{-2.575735}", "223{,}791", "2.5757345"]),
    ("Theorem 1.2, tail", "round12/root/tails.out", ["exponent 2.5751; prefactor 1-ln(2)"], []),
    ("Theorem 1.3, sharp exponent", "round14/asearch_cert.out",
     ["exponent upper 1e12 4052931321135 K finite-range bit_length 220", "full-log exponent upper (1e12) 4052932674136"],
     ["2^{-2^{220}}\\,H^{-4.052931321135}", "4.052932674136", "\\mu(\\ln3)\\le5.052931321135"]),
    ("Theorem 1.3, global prime estimate", "round15/notes/prime_join.md",
     ["2.45299e-12 at every x>=exp(100)"], ["2.45299\\cdot10^{-12}", "2.46\\cdot10^{-12}"]),
    ("Theorem 1.3, practical pairs", "round14/mesh_join.out",
     ["certified points 650901", "4.05445 8725", "4.05400 14459", "4.05390 18239"],
     ["(4.05445,\\ 8725)", "(4.05400,\\ 14459)", "(4.05390,\\ 18239)", "650{,}901"]),
    ("Theorem 1.6, ln 3 and log_2 3", "round14/mesh_join.out",
     ["optimal prefactor natural nu upper/1e9 4054540717", "optimal prefactor ratio nu upper/1e9 4054323765"],
     ["(\\ln3-1)\\,q^{-4.054540717}", "\\ln(4/3)\\,m^{-4.054323765}"]),
    ("Theorem 1.4", "round14/effective_raw.out",
     ["Sturm counted 52 interior extrema", "raw no-deletion exponent ceil(1e12 mu) = 14513535245481 loss K 255674909",
      "moderate all-height (new global psi 1+1/8000 with +824) 14518950200 /1e9, K 26778",
      "standalone all-height 14513967533 /1e9, K 502743",
      "far tail pure raw all-height ceil(1e12 mu) = 14513534407957 formal loss K<2^(2^438)"],
     ["(14.513535245481,\\ 255{,}674{,}909)", "(14.513967533,\\ 502{,}743)", "(14.518950200,\\ 26{,}778)",
      "(14.513534407957,\\,2^{2^{438}})", "\\mu(\\ln5)\\le15.513535245481"]),
    ("Theorem 1.6, ln 5 and log_2 5", "round14/effective_raw.out",
     ["endpoint exponent 14519845190 /1e9", "endpoint exponent 14518168733 /1e9"],
     ["(2-\\ln5)\\,q^{-14.519845190}", "\\ln(5/4)\\,m^{-14.518168733}"]),
    ("Theorem 1.5", "round16/pure/certificate.txt",
     ["Sturm distinct physical stationary points 71", "delta 23/500000000000000 mu <= 32343272197 /1e9 K <= 2^ 4336",
      "mu <= 32343274273 /1e9 K 549601367", "delta 1/4000 mu <= 32370127906 /1e9 K 115686",
      "mu <= 32354009292 /1e9 K 148687"],
     ["(32.343272197,\\ 2^{4336})", "(32.343274273,\\ 549{,}601{,}367)", "(32.354009292,\\ 148{,}687)",
      "(32.370127906,\\ 115{,}686)", "\\mu(\\ln7)\\le33.343272197"]),
    ("Theorem 1.6, log_2 7", "round16/pure/certificate.txt",
     ["homogeneous nu <= 32361637622 /1e9"], ["\\ln(8/7)\\,m^{-32.361637622}"]),
    ("Proposition 1.7", "round16/four/five4.out",
     ["mu ceil /1e6 106081624 intercept K 1764774142", "mu ceil /1e6 106447861 intercept K 216035", "rank 5"],
     ["2^{-1764774142}\\,H^{-106.081624}", "2^{-216035}\\,H^{-106.447861}"]),
    ("Proposition 4.2, saturation", "round14/bexact_content.out",
     ["undilated 5-surplus numerator 7 / 100000000000 limsup log Phi / h < 17651891 / 1e16"], ["1.7651891\\cdot10^{-9}"]),
    ("Theorem 4.3, floor", "round12/floor/floor_sharp.out", ["mu=4.0970000", "net log margin exceeds 0.00074421"], ["4.097"]),
    ("Theorem 4.3, relaxations", "round12/floor/equilibrium12.out",
     ["monic real-root relaxation in (2.35835954, 2.35835956)", "joint evaluation P(1225) relaxation in (2.94445757, 2.94445759)"],
     ["(2.35835954,2.35835956)", "(2.94445757,2.94445759)"]),
    ("Theorem 4.3, upper end", "round12/three/sharp.out",
     ["3000000 11950301 4110037919"], ["2^{-11950400}\\,H^{-4.110038}"]),
    ("Theorem 4.4 (i)", "round12/altfive/output.txt",
     ["All covered independent primitive triples: cleared peak > exp(.007*s), s>=2^20."], ["e^{0.007s}"]),
    ("Theorem 4.4 (ii)", "round14/bexact_pure_continuum.out",
     ["passed 253", "passed 717", "passed 3235", "passed 6654"], ["$253$, $717$, $3235$ and $6654$", "e^{0.12N-1}/(1280N)"]),
    ("Section 4.4, reflected triples", "round12/five/sym25.out",
     ["4360 no exponential decay: 4357"], ["4{,}360"]),
]


def main():
    paper = (ROOT / "tex" / "paper.tex").read_text(encoding="utf-8")
    bad = 0
    for statement, rel, needles, in_paper in ROWS:
        text = (CERT / rel).read_text(encoding="utf-8")
        miss = [s for s in needles if s not in text]
        miss_p = [s for s in in_paper if s not in paper]
        ok = not miss and not miss_p
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {statement:36s} {rel}")
        for s in miss:
            print(f"       not in the transcript: {s}")
        for s in miss_p:
            print(f"       not in paper.tex: {s}")
    if bad:
        sys.exit(f"{bad} statements failed")
    print(f"ALL {len(ROWS)} STATEMENTS MATCH")


if __name__ == "__main__":
    main()
