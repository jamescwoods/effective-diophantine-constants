#!/usr/bin/env python3
"""Generate appendix_body.tex and notes_macros.tex from the proof notes in certificates/.

    python3 tex/make_appendix.py

Each proof note is a Markdown file of the audited archives (see PROVENANCE.tsv).  This script converts
the notes with pandoc, in the order of the list below, and numbers them; the number of a note is its
section number in appendix.pdf and the value of the macro that paper.tex uses to cite it.  The two
generated files are part of the repository, so pandoc is needed only to regenerate them.
"""
from pathlib import Path
import sys

TEX = Path(__file__).resolve().parent
ROOT = TEX.parent
CERT = ROOT / "certificates"
sys.path.insert(0, str(TEX))
import mdsafe  # noqa: E402

EMPHASIZED = []

# (macro key, part, file under certificates/, title in the appendix, statements of the paper it supports)
NOTES = [
    ("PiRank", "A", "round13/rank/proof.md", "Rank at every index and simultaneous arithmetic for the three moments of π", "Theorem 1.1; Section 4.5"),
    ("PiPaths", "A", "round13/piarch/paths.md", "The two contours for π", "Theorem 1.1"),
    ("PiPrime", "A", "round13/piprime/proof.md", "Prime deletion for the three rows and the bound for all denominators", "Theorem 1.1"),
    ("PiBlocks", "A", "round13/fullblocks/proof.md", "Exact arithmetic on the first eight blocks", "Theorem 1.1"),
    ("PiBridge", "A", "round13/bridge/proof.md", "The largest possible prefactor for π", "Theorem 1.1"),
    ("LnTwo", "B", "round12/two/ln2.md", "An effective form of Marcovecchio's exponent for ln 2", "Theorem 1.2"),
    ("LnTwoPref", "B", "round12/root/prefactors.md", "Best-possible prefactors and certified finite ranges", "Theorems 1.2 and 1.6"),
    ("Exact", "C", "round14/aexact_proof.md", "The exact simultaneous derivative test; the reflected profile", "Theorems 1.3 and 4.1"),
    ("Reflected", "C", "round14/asearch_proof.md", "The reflected profile with a raised degree: exponent 4.052931321135", "Theorem 1.3"),
    ("PrimeJoin", "C", "round15/notes/prime_join.md", "Large arguments in the Chebyshev bounds", "Section 2.3; Theorem 1.3"),
    ("Logdel", "C", "round13/logdel/Proof.md", "Three-moment forms with a common deletion", "Theorem 1.3"),
    ("Limiting", "C", "round13/logdel/Limiting.md", "The limiting exponent of the unperturbed profile", "Theorem 1.3"),
    ("Mesh", "C", "round14/mesh_proof.md", "Practical height bounds from certified finite indices", "Theorems 1.3 and 1.6"),
    ("Grid", "C", "round14/aexact_grid_proof.md", "A finite-grid floor for the endpoint-only reflected model", "Section 4.5"),
    ("PNT", "C", "round14/asearch_pnt.md", "A prime estimate proved from scratch for very large arguments", "Remarks 3.1 and 3.2"),
    ("PNTaudit", "C", "round14/a_far_audit.md", "Line-by-line check of the preceding estimate", "Remarks 3.1 and 3.2"),
    ("FourMoments", "D", "round14/bexact_proof.md", "Four moments on three intervals: rank, clearing, deletion; saturation; pure triples", "Theorems 1.4 and 4.4; Proposition 4.2"),
    ("Effective", "D", "round14/effective_proof.md", "The effective four-moment estimate", "Theorems 1.4 and 1.6"),
    ("Compact", "D", "round14/bsearch_compact_proof.md", "A profile with one visible deletion gain", "Section 4.2"),
    ("Resonance", "D", "round14/bsearch_resonance.md", "Outward dilation at a saturated endpoint", "Section 4.2"),
    ("FourOld", "D", "round12/altfive/four_form.md", "The earlier four-number form", "Remark 3.2"),
    ("Seven", "E", "round16/pure/proof.md", "Four reflected moments for 1,ln 2,ln 3,ln 7", "Theorems 1.5 and 1.6"),
    ("Laurent", "E", "round16/four/proof.md", "Two Laurent certificates, including the five-number form", "Proposition 1.7"),
    ("FullLcm", "F", "round12/three/PROOF.md", "Two forms in 1,ln 2,ln 3 with a full least common multiple", "Theorem 4.3"),
    ("FloorEq", "F", "round12/floor/equilibrium12.md", "The two continuous minimax problems", "Theorem 4.3"),
    ("FloorDual", "F", "round12/floor/dual_floor12.md", "A certified lower bound for the four-prime method", "Theorem 4.3"),
    ("FloorDeg", "F", "round13/logalt/degree_proof.md", "The four-prime obstruction at every numerator degree", "Theorem 4.3"),
    ("FloorDirect", "F", "round13/logalt/direct_proof.md", "A scalar Laurent obstruction on [1,3]", "Section 4.3"),
    ("PureReflected", "F", "round12/five/Proof.md", "A barrier for reflected two-logarithm integrals", "Section 4.4"),
    ("PureLaurent", "F", "round12/altfive/proof.md", "Laurent integrals on (2,5)-smooth endpoint triples", "Theorem 4.4"),
    ("PiPerturb", "F", "round13/piprime/perturbation.md", "The first-order obstruction for adding a factor to Bai's window", "Section 4.5"),
    ("Mellin", "F", "round13/logmell/proof.md", "The two direct Mellin constructions for ln 3", "Section 4.5"),
    ("Reciprocal", "F", "round13/logmell/reciprocal.md", "A reciprocal scalar integral for ln 3", "Section 4.5"),
    ("Capacity", "F", "round16/pure/capacity_proof.md", "Reflected domains containing only ln 2 and ln 7", "Section 4.5"),
    ("PrimeSeven", "F", "round15/prime7/proof.md", "Bare endpoint profiles for the prime 7", "Section 4.5"),
]
PARTS = {
    "A": "π", "B": "ln 2", "C": "Forms in 1,ln 2,ln 3", "D": "Forms in 1,ln 2,ln 3,ln 5",
    "E": "Forms in 1,ln 2,ln 3,ln 7 and in five numbers", "F": "Obstructions",
}


# Typesetting-only normalizations: pandoc does not read "$ x$" (space after the opening dollar) as
# mathematics.  The files in certificates/ are not changed; each pattern must occur exactly once.
TYPESET = {
    "round12/two/ln2.md": [
        ("$ (-1)^{u-1}", "$(-1)^{u-1}"), ("$ (1+t)^{s+bn}\\log", "$(1+t)^{s+bn}\\log"),
        ("$ {r+bn\\choose", "${r+bn\\choose"), ("$ |Z+iu|", "$|Z+iu|"), ("$ (n/(h+b)", "$(n/(h+b)"),
    ],
    # a stray backslash before a closing dollar, and a file name set in mathematics
    "round14/bsearch_resonance.md": [("$kv_i\\$ is integral", "$kv_i$ is integral")],
    "round12/five/Proof.md": [("\\(\\texttt{trace_dual.json}\\)", "`trace_dual.json`")],
}


def convert(md_path):
    text = md_path.read_text(encoding="utf-8")
    for old, new in TYPESET.get(md_path.relative_to(CERT).as_posix(), []):
        if text.count(old) != 1:
            sys.exit(f"typesetting pattern {old!r} occurs {text.count(old)} times in {md_path}")
        text = text.replace(old, new)
    lines = text.splitlines()
    # the first heading of a note is replaced by the title given above
    for i, line in enumerate(lines):
        if line.strip():
            if line.startswith("#"):
                lines = lines[:i] + lines[i + 1:]
            break
    src = "\n".join(lines) + "\n"
    # mdsafe keeps the reader from taking carets, underscores and asterisks of plain-text formulas as
    # markup, and checks the result against the source (see mdsafe.py)
    emphasized = mdsafe.suspects(src)
    try:
        tex = mdsafe.convert(src, emphasized)
    except mdsafe.NoteError as err:
        sys.exit(f"{md_path.relative_to(CERT).as_posix()}: {err}")
    EMPHASIZED.append((md_path.relative_to(CERT).as_posix(), emphasized))
    return tex


def esc(path):
    return path.replace("_", "\\_")


def main():
    body = ["% Generated by make_appendix.py from the proof notes in certificates/. Do not edit by hand.\n"]
    macros = ["% Generated by make_appendix.py. Note numbers used by paper.tex.\n"]
    index = []
    part = None
    for k, (key, pt, rel, title, supports) in enumerate(NOTES, start=1):
        if pt != part:
            part = pt
            body.append(f"\n\\part*{{Part {pt}. {PARTS[pt]}}}\n\\addcontentsline{{toc}}{{part}}{{Part {pt}. {PARTS[pt]}}}\n")
        tex = convert(CERT / rel)
        body.append(f"\n\\notesection{{{title}}}{{certificates/{esc(rel)}}}{{{supports}}}\n")
        body.append(tex)
        macros.append(f"\\newcommand{{\\n{key}}}{{{k}}}\n")
        index.append(f"{k} & \\texttt{{{esc(rel)}}} & {supports}\\\\\n")
    macros.append(f"\\newcommand{{\\lastnote}}{{{len(NOTES)}}}\n")
    (TEX / "appendix_body.tex").write_text("".join(body), encoding="utf-8")
    (TEX / "notes_macros.tex").write_text("".join(macros), encoding="utf-8")
    table = ("\\begin{longtable}{@{}rp{0.47\\textwidth}p{0.38\\textwidth}@{}}\n\\toprule\n"
             "Note & File under \\texttt{certificates/} & Supports\\\\\n\\midrule\n\\endhead\n"
             + "".join(index) + "\\bottomrule\n\\end{longtable}\n")
    (TEX / "notes_index.tex").write_text(table, encoding="utf-8")
    report = ["Phrases set in italics in the appendix: those written between single asterisks in the notes.\n",
              "Every other asterisk and every underscore outside mathematics and code is printed literally.\n\n"]
    for rel, phrases in EMPHASIZED:
        if phrases:
            report.append(f"{rel}: " + "; ".join(phrases) + "\n")
    (TEX / "notes_emphasis.txt").write_text("".join(report), encoding="utf-8")
    print(f"{len(NOTES)} notes written; {sum(len(p) for _, p in EMPHASIZED)} emphasized phrases")


if __name__ == "__main__":
    main()
