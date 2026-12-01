#!/usr/bin/env python3
"""Unified verifier for the certificates behind

    Explicit all-height bounds and best-possible prefactors for pi and for
    linear forms in the logarithms of 2, 3, 5 and 7.

Usage (from any directory, Python 3.10+, without -O):

    python3 verify.py              the default checks
    python3 verify.py --full       all checks: adds the prime covers, the finite grids, the
                                   continued-fraction bridges and the long profile certificates
    python3 verify.py --list       list the checks and the statement each one supports
    python3 verify.py --only pi    run the checks whose label contains the given text
    python3 verify.py --jobs 2     run two checks at a time
    python3 verify.py --audit      afterwards run the independent audit programs (audit/run_audit.py)

A check runs one certificate program from certificates/.  It passes if the program exits with
status zero and, where a reference transcript is recorded, its standard output equals that
transcript; some checks also require listed strings in the output.  SHA256SUMS is checked before
and after the run.  Requirements: Python packages mpmath, sympy, numpy and scipy; a C++17 compiler;
for the continued-fraction bridges GMP (with gmpxx) and MPFR.  If the bridges cannot be built or
run, pass --cf-fallback to certify the same ranges with audit/cfbridge.py (python-flint).  No
network access is used.  Statement numbers refer to paper.pdf.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
CERT = ROOT / "certificates"
PY = sys.executable
CXX = os.environ.get("CXX", "g++")
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUNBUFFERED": "1", "PYTHONHASHSEED": "0",
       "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
ENV.pop("PYTHONOPTIMIZE", None)

D, F = "default", "full"


def T(label, level, rnd, prog, args, transcript, what, expect=()):
    """Python program run from the root of its round; standard output must equal the transcript."""
    return dict(label=label, level=level, kind="root", rnd=rnd, prog=prog, args=list(args),
                transcript=transcript, what=what, expect=list(expect))


def S(label, level, rnd, prog, args, what, expect=(), transcript=None, fallback=None):
    """Python program run from its own directory; exit status, required strings and, where one is
    recorded, the transcript (path relative to the root of the round)."""
    return dict(label=label, level=level, kind="dir", rnd=rnd, prog=prog, args=list(args),
                transcript=transcript, what=what, expect=list(expect), fallback=fallback)


def C(label, level, rnd, src, args, transcript, what, fallback=None):
    """C++ continued-fraction bridge: compiled in a temporary directory, output must equal the transcript."""
    return dict(label=label, level=level, kind="cf", rnd=rnd, prog=src, args=list(args),
                transcript=transcript, what=what, expect=[], fallback=fallback)


def B(label, level, rnd, func, what):
    """A sequence of steps implemented below."""
    return dict(label=label, level=level, kind="builtin", rnd=rnd, prog=func, args=[], transcript=None,
                what=what, expect=[])


R14_CODE = {
    "sample": "from bexact import run; run()",
    "edge": "from bexact import edge_cases; edge_cases()",
    "six": "from bexact import run; run(((38,52,34,30),89),aux=(((-75,2),2),((1740,-84,1),2)))",
}

CHECKS = [
    # ---------------------------------------------------------------- prime-number inputs (Section 2.3)
    B("primes/table8", D, 14, "table8",
      "Section 2.3: Table 8 of Broadbent et al. as transcribed (58 rows, digest, the maxima used)"),
    S("primes/table8-join", D, 15, "notes/prime_join.py", [],
      "Section 2.3, (3): Table 8 joined with the bound for x >= e^3000 gives 2.46e-12 for all x >= e^100",
      ["relative psi error <=2.45299e-12"]),
    # ---------------------------------------------------------------- pi (Theorem 1.1)
    T("pi/contours", D, 13, "piarch/contours.py", [], "piarch/contours.out",
      "Theorem 1.1: stationary points and directed bounds on both contours"),
    T("pi/primitives", D, 13, "piarch/primitives.py", [], "piarch/primitives.out",
      "Theorem 1.1: primitives and elementary logarithm enclosures"),
    T("pi/machin", D, 13, "piarch/machin.py", [], "piarch/machin.out",
      "Theorem 1.1: enclosures of pi and of the arctangents used"),
    T("pi/rank", D, 13, "rank/finite_rank.py", [], "rank/finite_rank.out",
      "Theorem 1.1: independence of the moments and simultaneous clearing on exact rows"),
    T("pi/cartier-ceiling", D, 13, "rank/cartier_ceiling.py", [], "rank/cartier_ceiling.out",
      "Section 4.5: the band of primes that no three-moment clearing can remove"),
    T("pi/blocks-residue", D, 13, "fullblocks/residue.py", [], "fullblocks/residue.out",
      "Theorem 1.1: exact residues of the first eight blocks"),
    T("pi/blocks-contiguity", D, 13, "fullblocks/contiguity_check.py", [], "fullblocks/contiguity_check.out",
      "Theorem 1.1: second construction of the same rational pairs"),
    T("pi/blocks-reconstruct", D, 13, "fullblocks/reconstruct.py", [], "fullblocks/reconstruct.out",
      "Theorem 1.1: the 24 reduced rational pairs and the converse deletion test"),
    T("pi/blocks-quadrature", F, 13, "fullblocks/quadrature.py", [], "fullblocks/quadrature.out",
      "Theorem 1.1: independent quadrature on both contours, blocks 1 and 2"),
    T("pi/prime-windows", D, 13, "piprime/prime_windows.py", [], "piprime/prime_windows.out",
      "Theorem 1.1: 2,784 cells, lower bound for the prime sums, exponent 7.101862832356352 and prefactor"),
    T("pi/perturbation", D, 13, "piprime/perturbation.py", [], "piprime/perturbation.out",
      "Section 4.5: first-order obstruction to adding a factor to Bai's parameters"),
    T("pi/tail", D, 13, "bridge/tail13.py", [], "bridge/tail13.out",
      "Theorem 1.1 (best prefactor): analytic tail"),
    T("pi/prime-cover", F, 13, "bridge/prime_pi.py", ["51200", "2300", "26"], "bridge/mix2.out",
      "Theorem 1.1 (best prefactor): finite cover with 1,363,344 samples, exponent 6.1041055"),
    C("pi/cf-bridge", F, 13, "bridge/cf_pi.cpp", ["67108864"], "bridge/cf_pi_26.out",
      "Theorem 1.1 (best prefactor): |q pi - p| > 1/(2 q^(5/2)) for 2 <= q <= 2^(2^26)",
      fallback=("pi", "67108864")),
    # ---------------------------------------------------------------- ln 2 (Theorem 1.2)
    T("ln2/rows-rank-rates", D, 12, "two/verify_two.py", [], "two/verify_two.out",
      "Theorem 1.2: rows n <= 10, rank two, prime deletion, both rates, the exponent 2.574553903"),
    T("ln2/tail", D, 12, "root/tails.py", [], "root/tails.out",
      "Theorem 1.2 (best prefactor): analytic tail"),
    T("ln2/prime-cover", F, 12, "root/prime_sweep.py", [], "root/sweep5.log",
      "Theorem 1.2 (best prefactor): finite cover with 223,791 samples, exponent 2.575735"),
    C("ln2/cf-bridge", F, 12, "root/bridge.cpp", ["2", "natural", "33554432"], "root/bridge_2_deep.out",
      "Theorem 1.2 (best prefactor): |q ln 2 - p| > 1/(2 q^(5/2)) for 2 <= q <= 2^(2^25)",
      fallback=("ln2", "33554432")),
    # ---------------------------------------------------------------- 1, ln 2, ln 3 (Theorems 1.3 and 1.6)
    T("ln23/exact", D, 14, "aexact.py", [], "aexact.out",
      "Theorem 1.3: rank three, clearing and deletion on exact rows of the reflected profile"),
    T("ln23/exact-rounded", D, 14, "aexact.py", ["--rounded"], "aexact_rounded.out",
      "Theorem 1.3: the same for the profile with r = ceil(N/20000000)"),
    T("ln23/endpoint", D, 14, "aexact_endpoint.py", [], "aexact_endpoint.out",
      "Theorem 1.3: endpoint contents and the endpoint multiplier"),
    T("ln23/reflected-certificate", D, 14, "asearch_cert.py", [], "asearch_cert.out",
      "Theorem 1.3: directed rates U, V, c and the exponent 4.052931321135 with K < 2^220"),
    T("ln23/practical-23", D, 14, "aexact.py", ["11", "12", "12", "23"], "practical_23.out",
      "Theorem 1.3 (practical pairs): exact rows and deletion for (11,12,12;23)"),
    T("ln23/practical-25", D, 14, "aexact.py", ["12", "13", "13", "25"], "practical_25.out",
      "Theorem 1.3 (practical pairs): exact rows and deletion for (12,13,13;25)"),
    T("ln23/practical-27", D, 14, "aexact.py", ["13", "14", "14", "27"], "practical_27.out",
      "Theorem 1.3 (practical pairs): exact rows and deletion for (13,14,14;27)"),
    T("ln23/mesh-rates", D, 14, "mesh_arch.py", [], "mesh_arch.out",
      "Theorem 1.3 (practical pairs): archimedean rates of the three profiles"),
    B("ln23/height-cover", F, 14, "r14_mesh",
      "Theorems 1.3 and 1.6: prime-cost meshes, the join (K = 8725 at 4.05445), exponents 4.054540717 and 4.054323765"),
    T("ln23/deletion-forms", D, 13, "logdel/prime_forms.py", [], "logdel/prime_forms.out",
      "Theorem 1.3: the three-moment forms of the earlier round (rows, rank, rates for B = 23, 25, 27)"),
    T("ln23/limiting", D, 13, "logdel/limiting.py", [], "logdel/limiting.out",
      "Theorem 1.3: limiting exponent of (13,14,14;27) and of its neighbours"),
    T("ln23/older-profile", D, 13, "logdel/sharp_obstruction.py", [], "logdel/sharp_obstruction.out",
      "Section 4.3: the support test on the full-lcm profile"),
    # ---------------------------------------------------------------- 1, ln 2, ln 3, ln 5 (Theorems 1.4 and 1.6)
    T("ln235/winner", D, 14, "effective_winner.py", ["wide"], "effective_winner.out",
      "Theorem 1.4: the 22-factor profile with deletion (14.513540402276)"),
    T("ln235/winner-raw", D, 14, "effective_winner.py", ["raw"], "effective_raw.out",
      "Theorems 1.4 and 1.6: 52 maxima, the three pairs, exponents 14.519845190 and 14.518168733"),
    T("ln235/winner-compact", D, 14, "effective_winner.py", ["compact"], "effective_compact.out",
      "Section 4.2: the compact eight-factor profile"),
    T("ln235/exact-winners", D, 14, "bexact_winners.py", [], "bexact_winners.out",
      "Theorem 1.4: exact rows, rank four, clearing and quadrature for the reference profiles"),
    T("ln235/exact-sample", D, 14, "@sample", [], "bexact-sample.txt",
      "Theorem 1.4: exact four-moment rows on sample profiles"),
    T("ln235/exact-edge", D, 14, "@edge", [], "bexact-edge.txt",
      "Theorem 1.4: rank four at the degree boundaries"),
    T("ln235/exact-six", D, 14, "@six", [], "bexact-six.txt",
      "Theorem 1.4: exact rows for a six-factor profile with auxiliary factors"),
    B("ln35/cf-bridges", F, 14, "r14_bridges",
      "Theorem 1.6: |q a - p| > 1/(2 q^(5/2)) for a = ln 3, log_2 3, ln 5, log_2 5 up to 2^(2^24), 2^(2^25), 2^(2^23), 2^(2^24); psi offsets"),
    T("ln235/r12-form", F, 12, "altfive/four_form.py", [], "altfive/four_form.out",
      "Remark 3.2: the earlier 10- and 14-factor forms"),
    T("ln235/r12-form-sharp", F, 12, "altfive/four_form_sharp.py", [], "altfive/four_form_sharp.out",
      "Remark 3.2: the earlier form, sharp rows (14.54319874)"),
    T("ln235/r12-psi", F, 12, "altfive/psi_transition.py", [], "altfive/psi_transition.out",
      "Remark 3.2: prime-table transition for the earlier form"),
    # ---------------------------------------------------------------- 1, ln 2, ln 3, ln 7 (Theorems 1.5 and 1.6) and five numbers
    S("ln237/form", D, 16, "pure/bls.py", [],
      "Theorems 1.5 and 1.6: the S = 3315 profile, 71 stationary points, rank four on exact rows, all pairs, 32.361637622",
      ["Sturm distinct physical stationary points 71", "mu <= 32343272197 /1e9 K <= 2^ 4336",
       "mu <= 32343274273 /1e9 K 549601367", "mu <= 32354009292 /1e9 K 148687",
       "delta 1/4000 mu <= 32370127906 /1e9 K 115686", "homogeneous nu <= 32361637622 /1e9",
       "8 exact cleared rank four"], transcript="pure/certificate.txt"),
    S("ln237/prime-envelope", D, 16, "pure/mesh.py", [],
      "Theorem 1.5 (practical pairs): the sieved offsets of psi for the eight slopes",
      ["den 4000 offset 394", "den 10000 offset 1081"], transcript="pure/prime_envelope.txt"),
    S("ln237/cf-bands", F, 16, "pure/cf.py", [],
      "Theorem 1.6 (log_2 7): |k - m log_2 7| > 1/(2 m^(5/2)) for 2 <= m <= 2^(2^24)",
      ["2 through 2^2048: |k-m theta| > 1/(2 m^(5/2))"], transcript="pure/cf_bands.txt",
      fallback=("log27", "16777216")),
    S("ln2357/five-numbers", D, 16, "four/verify.py", [],
      "Proposition 1.7: the five-number form (106.081624 and 106.447861), rank five on exact rows; the Laurent form on (54,56,63,72)"),
    # ---------------------------------------------------------------- obstructions (Section 4)
    T("exactness/criterion", D, 14, "aexact_cartier.py", [], "aexact_cartier.out",
      "Theorem 4.1: the criterion on 195,025 multiplicity vectors and on true denominators"),
    T("exactness/example-p11", D, 14, "alignment_example.py", [], "alignment_example.out",
      "Theorem 4.1: the (3,1,2;4), n = 2, p = 11 example, where 2pE = -3 and deletion fails"),
    T("saturation/content", D, 14, "bexact_content.py", [], "bexact_content.out",
      "Proposition 4.2: the binomial divisor; limsup ln Phi / h < 1.7651891e-9 for the four-number profile"),
    T("saturation/resonance", D, 14, "bsearch_resonance.py", [], "bsearch_resonance.out",
      "Section 4.2: the dilation law for the deleted mass"),
    T("saturation/compact-chamber", D, 14, "bsearch_compact_certificate.py", [], "bsearch_compact_certificate.out",
      "Section 4.2: the B = 2981 profile and the saving due to deletion alone"),
    T("saturation/literal-2981", F, 14, "bsearch_literal.py", [], "bsearch_literal.out",
      "Section 4.2: the eight literal blocks of the B = 2981 profile"),
    T("floor/equilibria", D, 12, "floor/equilibrium12.py", [], "floor/equilibrium12.out",
      "Theorem 4.3: the two continuous relaxations (2.3584 and 2.9445)"),
    T("floor/witness-4094", D, 12, "floor/arithmetic_floor12.py", [], "floor/arithmetic_floor12.out",
      "Theorem 4.3: dual witness at 4.094"),
    T("floor/witness-4097", D, 12, "floor/arithmetic_floor12.py", ["floor/floor_sharp.json"], "floor/floor_sharp.out",
      "Theorem 4.3: dual witness at 4.097"),
    T("floor/resultant-controls", D, 12, "floor/resultant_controls.py", [], "floor/resultant_controls.out",
      "Theorem 4.3: the resultant inequalities on exact examples"),
    T("floor/degree", D, 13, "logalt/degree_floor.py", [], "logalt/degree_floor.out",
      "Theorem 4.3: the floor 4.097 at every degree ratio"),
    T("floor/full-lcm-compact", D, 12, "three/verify_three.py", [], "three/compact.out",
      "Theorem 4.3 (upper end): the 16-factor full-lcm profile (4.110543)"),
    T("floor/full-lcm-sharp", F, 12, "three/verify_three.py", ["--sharp"], "three/sharp.out",
      "Theorem 4.3 (upper end): the 23-factor full-lcm profile (4.110038)"),
    T("floor/direct-4235", D, 13, "logalt/direct_floor.py", [], "logalt/direct_floor.out",
      "Section 4.3: the floor 4.235 for the direct construction on [1,3]"),
    T("pure25/laurent", D, 12, "altfive/laurent_obstruction.py", [], "altfive/output.txt",
      "Theorem 4.4 (i): the smooth triples, the nine survivors and the four exceptions"),
    T("pure25/lattice-duals", D, 12, "altfive/finite_basis.py", [], "altfive/finite_basis.out",
      "Section 4.4: finite-factor search on the four exceptional triples"),
    T("pure25/bound", D, 14, "bexact_pure_bound.py", [], "bexact_pure_bound.out",
      "Theorem 4.4 (ii): lower bounds for the 44,805 profiles with 2 <= B <= 20 on each triple"),
    T("pure25/continuum", D, 14, "bexact_pure_continuum.py", [], "bexact_pure_continuum.out",
      "Theorem 4.4 (ii): all endpoint exponents (253, 717, 3235 and 6654 boxes)"),
    T("pure25/reflected", D, 12, "five/sym25.py", [], "five/sym25.out",
      "Section 4.4: the 4,360 reflected triples"),
    T("grid/400", D, 14, "aexact_grid.py", ["400"], "aexact_grid.out",
      "Section 4.5: finite grid of 1,936,769 profiles at the 4.00 level"),
    T("grid/404", D, 14, "aexact_grid.py", ["404"], "aexact_grid_404.out",
      "Section 4.5: the grid at 4.04"),
    T("grid/405", D, 14, "aexact_grid.py", ["405"], "aexact_grid_405.out",
      "Section 4.5: the grid at 4.05"),
    T("grid/sharp", D, 14, "aexact_grid.py", ["40520", "60", "10000"], "aexact_grid_sharp.out",
      "Section 4.5: the grid at 4.0520"),
    T("grid/fine", D, 14, "aexact_grid_fine.py", [], "aexact_grid_fine.out",
      "Section 4.5: (13,14,14;27) is the unique minimiser of the bare estimate"),
    T("mellin/half-pole", D, 13, "logmell/half_pole.py", [], "logmell/half_pole.out",
      "Section 4.5: Mellin constructions for ln 3, half-pole profile"),
    T("mellin/half-ratio", D, 13, "logmell/half_ratio.py", [], "logmell/half_ratio.out",
      "Section 4.5: Mellin constructions for ln 3, ratio profile"),
    T("mellin/arithmetic", F, 13, "logmell/mellin_arithmetic.py", [], "logmell/mellin_arithmetic.out",
      "Section 4.5: the exact denominator 2^(dn+1-v)"),
    T("mellin/profile-barrier", D, 13, "logmell/profile_barrier.py", [], "logmell/profile_barrier.out",
      "Section 4.5: barrier for the Mellin profiles"),
    T("mellin/reciprocal", D, 13, "logmell/reciprocal.py", [], "logmell/reciprocal.out",
      "Section 4.5: the reciprocal integral and its floor 6.915"),
    S("pure27/capacity", D, 16, "pure/capacity.py", [],
      "Section 4.5: 461 of 465 reflected domains with only ln 2 and ln 7 excluded",
      ["461 of 465 primitive reflected triples"]),
    S("pure27/diagnostic", D, 16, "pure/diagnostic.py", [],
      "Section 4.5: lower witnesses for the eight exploratory profiles on the surviving domains"),
    S("pure27/chambers", D, 16, "pure/chambers.py", [],
      "Section 4.5: deletion-chamber diagnostic for the screened profiles (no deletion is used in Theorem 1.5)"),
    S("pure27/laurent-domains", D, 16, "four/domains.py", [],
      "Section 4.5: screen of ordinary Laurent domains with bare endpoint factors (a screen, not a proof)",
      ["primitive unimodular tuples 1542"]),
    S("pure27/bare-profiles", F, 15, "prime7/verify.py", [],
      "Section 4.5: bare endpoint profiles fail on four domains for the prime 7",
      ["independent rectangular deletion-mass tests: 735"], transcript="prime7/replay.txt"),
]


# --------------------------------------------------------------------------- helpers

def norm(text):
    return text.replace("\r\n", "\n").strip()


def rnd_dir(rnd):
    return CERT / f"round{rnd}"


def has_mpfr_header():
    with TemporaryDirectory() as tmp:
        src = Path(tmp) / "t.cpp"
        src.write_text("#include <mpfr.h>\nint main(){return 0;}\n")
        r = subprocess.run([CXX, "-std=c++17", "-fsyntax-only", str(src)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        return r.returncode == 0


def build_cf(source, exe):
    """Compile a continued-fraction program.  HAS_MPFR_H is defined exactly when <mpfr.h> exists, which
    some of the programs need in order to use the header's own rounding-mode type."""
    flags = [CXX, "-O3", "-std=c++17"] + (["-DHAS_MPFR_H=1"] if has_mpfr_header() else []) + [str(source), "-o", str(exe)]
    out = ""
    for libs in (["-lgmpxx", "-lgmp", "-lmpfr"], ["-lgmpxx", "-l:libmpfr.so.6", "-lgmp"], ["-lgmpxx", "-lgmp", "-l:libmpfr.so.6"]):
        r = subprocess.run(flags + libs, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode == 0:
            return True, ""
        out = r.stdout
    return False, out


def run_cmd(cmd, cwd):
    r = subprocess.run([str(c) for c in cmd], cwd=cwd, env=ENV, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return r.returncode, r.stdout


def compare(out, transcript_path, transform=None):
    want = norm(Path(transcript_path).read_text(encoding="utf-8"))
    got = norm(out)
    if transform:
        want, got = transform(want), transform(got)
    return want == got


def fallback_cf(target, top):
    """Independent certificate with Arb and a separately written half-GCD (audit/cfbridge.py)."""
    code, out = run_cmd([PY, ROOT / "audit" / "cfbridge.py", top, target], ROOT / "audit")
    ok = code == 0 and ("contiguous 2^64 -> 2^%s" % top) in out
    return ok, out + "\n[certified by audit/cfbridge.py instead of the C++ bridge]"


# --------------------------------------------------------------------------- built-in sequences

def table8(_opts):
    rows = [s for s in (rnd_dir(14) / "prime_table8.txt").read_text().splitlines() if s and not s.startswith("#")]
    digest = hashlib.sha256(("\n".join(rows) + "\n").encode()).hexdigest()
    tab = [(int(i), Fraction(v)) for i, v in (s.split() for s in rows)]
    ok = (len(rows) == 58 and digest == "8b07f05e1f3cc0c10a993ea572378f817f7c9407bca9eb0421f9398069493ec2"
          and tab[0][0] == 20 and tab[-1][0] == 25000
          and all(a < b and v > w > 0 for (a, v), (b, w) in zip(tab, tab[1:]))
          and all(max(v for k, v in tab if k >= b) == Fraction(cap)
                  for b, cap in [(100, "2.45299e-12"), (3000, "4.59972e-14"), (8000, "1.97611e-25")]))
    return ok, "58 rows, digest %s" % digest


def r14_mesh(_opts):
    """Regenerate the sample covers and the height joins of Round 14 in a temporary directory."""
    src = rnd_dir(14)
    log = []
    with TemporaryDirectory(prefix="mesh-") as tmp:
        wd = Path(tmp)
        for p in src.iterdir():
            if p.is_file() and p.suffix in (".py", ".json", ".cpp", ".out", ".in") and p.stat().st_size < 3_000_000:
                shutil.copyfile(p, wd / p.name)
        base = lambda s: s.replace("round14/m", "m").replace("round14/fourmesh", "fourmesh")
        steps = [
            ([PY, "mesh_data.py"], None, None),
            ([CXX, "-O3", "-std=c++17", "mesh.cpp", "-o", wd / "mesh"], None, None),
            ([wd / "mesh", "m23.in", "m25.in", "m27.in"], "mesh_raw.out", base),
            ([PY, "mesh_join.py"], "mesh_join.out", None),
            ([wd / "mesh", "fourmesh.in"], "fourmesh.out", base),
            ([PY, "mesh_four.py", "bsearch_cubic_final.json"], "mesh_four.out", None),
            ([PY, "mesh_four.py", "bsearch_win.json"], "mesh_four_win.out", None),
        ]
        for cmd, ref, tr in steps:
            code, out = run_cmd(cmd, wd)
            name = " ".join(Path(str(c)).name for c in cmd[:3])
            if code:
                return False, "\n".join(log) + f"\n{name} exited {code}\n{out[-3000:]}"
            if ref and not compare(out, src / ref, tr):
                return False, "\n".join(log) + f"\n{name}: output differs from {ref}\n{out[-3000:]}"
            log.append(f"ok  {name}" + (f"  = {ref}" if ref else ""))
    return True, "\n".join(log)


def r14_bridges(opts):
    """The four continued-fraction bridges for ln 3, log_2 3, ln 5, log_2 5 and the psi offsets."""
    src = rnd_dir(14)
    log = []
    with TemporaryDirectory(prefix="bridges-") as tmp:
        wd = Path(tmp)
        exe = wd / "bridge"
        built, msg = (False, "fallback requested") if opts.cf_fallback else build_cf(src / "bridges/bridge.cpp", exe)
        targets = {(3, "natural"): "ln3", (3, "ratio"): "log23", (5, "natural"): "ln5", (5, "ratio"): "log25"}
        for a, mode, bits in [(3, "natural", 24), (3, "ratio", 25), (5, "natural", 23), (5, "ratio", 24)]:
            ref = f"bridges/bridge_{a}_{mode}.out"
            if built:
                code, out = run_cmd([exe, a, mode, 1 << bits], wd)
                if code or not compare(out, src / ref):
                    return False, "\n".join(log) + f"\nbridge {a} {mode}: exit {code} or output differs from {ref}\n{out[-3000:]}"
                log.append(f"ok  bridge {a} {mode} 2^{bits}  = {ref}")
            else:
                ok, out = fallback_cf(targets[(a, mode)], str(1 << bits))
                if not ok:
                    return False, "\n".join(log) + f"\ncould not build the bridge ({msg[-800:]}) and the fallback failed\n{out[-3000:]}"
                log.append(f"ok  {targets[(a, mode)]} 2^{bits} by audit/cfbridge.py")
        code, out = run_cmd([PY, src / "effective_bridge/psi_transition.py"], wd)
        if code or not compare(out, src / "effective_psi_all.out"):
            return False, "\n".join(log) + f"\npsi_transition.py: exit {code} or output differs from effective_psi_all.out\n{out[-3000:]}"
        log.append("ok  psi_transition.py  = effective_psi_all.out")
    return True, "\n".join(log)


BUILTIN = {"table8": table8, "r14_mesh": r14_mesh, "r14_bridges": r14_bridges}


# --------------------------------------------------------------------------- engine

def run_check(c, opts):
    base = rnd_dir(c["rnd"])
    if c["kind"] == "builtin":
        return BUILTIN[c["prog"]](opts)
    if c["kind"] == "cf":
        if opts.cf_fallback:
            return fallback_cf(*c["fallback"])
        with TemporaryDirectory(prefix="cf-") as tmp:
            exe = Path(tmp) / "bridge"
            built, msg = build_cf(base / c["prog"], exe)
            if not built:
                return False, msg + "\n[the bridge could not be built; rerun with --cf-fallback]"
            code, out = run_cmd([exe, *c["args"]], base)
    elif c["kind"] == "root":
        if c["prog"].startswith("@"):
            cmd = [PY, "-c", R14_CODE[c["prog"][1:]]]
        else:
            cmd = [PY, c["prog"], *c["args"]]
        code, out = run_cmd(cmd, base)
    else:
        if opts.cf_fallback and c.get("fallback"):
            return fallback_cf(*c["fallback"])
        file = base / c["prog"]
        code, out = run_cmd([PY, "-B", file.name, *c["args"]], file.parent)
    if code:
        return False, out + f"\n[exit status {code}]"
    if c["transcript"] and not compare(out, base / c["transcript"]):
        return False, out[-6000:] + f"\n[output differs from {c['transcript']}]"
    missing = [s for s in c["expect"] if s not in out]
    if missing:
        return False, out[-6000:] + f"\n[missing expected output: {missing}]"
    return True, out


def manifest_check(tag):
    lines = (ROOT / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA256 mismatch for {name} ({tag})")
    print(f"SHA256SUMS: {len(lines)} files verified ({tag})", flush=True)


def describe(c):
    if c["kind"] == "builtin":
        return f"round{c['rnd']} [{c['prog']}]"
    prog = "python -c ..." if c["prog"].startswith("@") else c["prog"]
    return f"round{c['rnd']}/{prog} {' '.join(c['args'])}".rstrip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true", help="also run the long checks")
    ap.add_argument("--list", action="store_true", help="list the checks and exit")
    ap.add_argument("--only", metavar="TEXT", action="append", help="run only the checks whose label contains TEXT (repeatable)")
    ap.add_argument("--jobs", type=int, default=1, help="number of checks run at the same time (default 1)")
    ap.add_argument("--verbose", action="store_true", help="print the full output of every check")
    ap.add_argument("--cf-fallback", action="store_true",
                    help="certify the continued-fraction ranges with audit/cfbridge.py (python-flint) instead of the C++ bridges")
    ap.add_argument("--no-manifest", action="store_true", help="skip the SHA256SUMS check (for development)")
    ap.add_argument("--audit", action="store_true", help="afterwards run the independent audit programs in audit/")
    opts = ap.parse_args()
    if not __debug__:
        raise SystemExit("run without -O: the certificate programs use assertions")
    if opts.jobs < 1:
        ap.error("--jobs must be positive")
    if opts.list:
        for c in CHECKS:
            print(f"{c['label']:28s} [{c['level']:7s}] {describe(c)}\n{'':28s} {c['what']}")
        return
    selected = [c for c in CHECKS if (opts.full or c["level"] == D)
                and (not opts.only or any(t in c["label"] for t in opts.only))]
    if not selected:
        ap.error("no check selected")
    if not opts.no_manifest:
        manifest_check("before")
    failed = []
    start = time.time()

    def job(c):
        t0 = time.time()
        try:
            ok, out = run_check(c, opts)
        except Exception as exc:  # a missing tool, for example
            ok, out = False, f"{type(exc).__name__}: {exc}"
        return c, ok, out, time.time() - t0

    with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
        for fut in as_completed([pool.submit(job, c) for c in selected]):
            c, ok, out, dt = fut.result()
            print(f"{'PASS' if ok else 'FAIL'}  {c['label']:28s} {dt:8.1f} s   {c['what']}", flush=True)
            if opts.verbose or not ok:
                print(out[-6000:], flush=True)
            if not ok:
                failed.append(c["label"])
    if not opts.no_manifest:
        manifest_check("after")
    if failed:
        raise SystemExit(f"FAILED: {sorted(failed)}")
    mode = "full" if opts.full else "default"
    print(f"All {len(selected)} checks passed ({mode} mode, {time.time() - start:.0f} s).", flush=True)
    if opts.audit:
        raise SystemExit(subprocess.run([PY, str(ROOT / "audit" / "run_audit.py")], env=ENV).returncode)


if __name__ == "__main__":
    main()
