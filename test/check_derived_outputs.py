#!/usr/bin/env python3
"""Check that every derived artifact in results/ still matches the raw data.

The repository ships both the per-cell raw outputs and the tables/CSVs built
from them. This test regenerates the derived files into a scratch directory and
compares, so a raw-data update that forgets to rebuild a table fails loudly.

Also pins the headline numbers of the paper's benchmark table, so an accidental
change to the raw cells is caught even if every script is rerun consistently.

Run from the repository root:  python3 test/check_derived_outputs.py
"""
import csv, filecmp, glob, os, re, shutil, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
fails = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  -- {detail}" if detail and not ok else ""))
    if not ok:
        fails.append(name)


# ---------------------------------------------------------------- CUTEst ----
EXPECTED = {"PG_scalar": 259, "PG_curvature": 265, "GN_scalar": 265,
            "GN_curvature": 276, "PL_scalar": 282, "PL_curvature": 294}

counts = {}
for d in sorted(glob.glob("results/cutest/raw_*")):
    variant = os.path.basename(d)[len("raw_"):]
    rows = []
    for f in glob.glob(os.path.join(d, "*.csv")):
        r = list(csv.DictReader(open(f)))
        if r:
            rows.append(r[0])
    counts[variant] = (sum(r["success"] == "true" for r in rows), len(rows))

check("CUTEst: all six arms present", set(counts) == set(EXPECTED),
      f"found {sorted(counts)}")
for v, exp in EXPECTED.items():
    got, n = counts.get(v, (None, None))
    check(f"CUTEst {v}: {exp}/344 solved", (got, n) == (exp, 344),
          f"got {got}/{n}")

# fo_so_iterations_*.csv must be reproducible from the raw cells
with tempfile.TemporaryDirectory() as tmp:
    for d in glob.glob("results/cutest/raw_*"):
        os.symlink(os.path.abspath(d), os.path.join(tmp, os.path.basename(d)))
    subprocess.run([sys.executable, "scripts/cutest/build_iteration_comparison.py", tmp],
                   check=True, stdout=subprocess.DEVNULL)
    for arm in ("PG", "GN", "PL"):
        a = os.path.join(tmp, f"scalar_vs_curvature_iterations_{arm}.csv")
        b = f"results/cutest/scalar_vs_curvature_iterations_{arm}.csv"
        check(f"scalar_vs_curvature_iterations_{arm}.csv matches the raw cells",
              filecmp.cmp(a, b, shallow=False))

# ------------------------------------------------------------------ QCQP ----
# Paper campaign (paper-text instances, settings pcvx/pncvx)
pcells = glob.glob("results/qcqp/cells_paper/*.csv")
check("QCQP paper: 50 instance cells", len(pcells) == 50, f"found {len(pcells)}")
p_ismfd_cert = sum(
    1 for f in pcells for r in csv.DictReader(open(f))
    if r["method"] == "ISMFD" and float(r["kkt"]) <= 1e-4)
check("QCQP paper: ISMFD certifies 49 of 50 instances", p_ismfd_cert == 49,
      f"got {p_ismfd_cert}")

# Companion campaign (released-generator instances, settings cvx/ncvx)
cells = glob.glob("results/qcqp/cells_companion/*.csv")
check("QCQP companion: 50 instance cells", len(cells) == 50, f"found {len(cells)}")

methods, dims = set(), set()
for f in cells:
    for r in csv.DictReader(open(f)):
        methods.add(r["method"])
        dims.add((r["setting"], int(r["n"])))
check("QCQP: both methods in every cell", methods == {"ISMFD", "LCPG"},
      f"found {methods}")
check("QCQP: 2 settings x 5 dimensions", len(dims) == 10, f"found {len(dims)}")

ismfd_certified = sum(
    1 for f in cells for r in csv.DictReader(open(f))
    if r["method"] == "ISMFD" and float(r["kkt"]) <= 1e-4)
check("QCQP companion: ISMFD certifies all 50 instances", ismfd_certified == 50,
      f"got {ismfd_certified}")

out = subprocess.run([sys.executable, "scripts/qcqp/make_tables.py",
                      "results/qcqp"], check=True, capture_output=True, text=True)
committed = open("results/qcqp/tables.tex").read()
check("results/qcqp/tables.tex matches the cells", out.stdout == committed)

# --------------------------------------------------------------- waternet ---
summary = {r["solver"]: r for r in
           csv.DictReader(open("results/waternet/summary.csv"))}
ismfd = summary.get("ISMFD")
check("waternet: ISMFD solves in 3 iterations",
      ismfd is not None and int(ismfd["iterations"]) == 3,
      f"got {ismfd and ismfd['iterations']}")
check("waternet: ISMFD keeps the multipliers bounded",
      ismfd is not None and float(ismfd["max_dual"]) < 1.0,
      f"got {ismfd and ismfd['max_dual']}")
check("waternet: Ipopt without bound relaxation blows up",
      float(summary["Ipopt w/o perturb"]["max_dual"]) > 1e6)

# trajectory file: paper-notation header and agreement with the summary
with open("results/waternet/dual_trajectories.csv") as fh:
    header = fh.readline().strip()
    traj = list(csv.DictReader(fh, fieldnames=header.split(",")))
check("waternet: trajectory column is lambda_hat_E_inf",
      header == "solver,iter,lambda_hat_E_inf", f"got {header}")
ism_tail = [float(r["lambda_hat_E_inf"]) for r in traj if r["solver"] == "ISMFD"]
check("waternet: ISMFD trajectory ends at the certified multiplier norm",
      ism_tail and abs(ism_tail[-1] - float(summary["ISMFD"]["max_dual"])) < 1e-6,
      f"traj end {ism_tail and ism_tail[-1]}, summary {summary['ISMFD']['max_dual']}")

# certify.log speaks the paper's residual notation, not retired names
log = open("results/waternet/certify.log").read()
check("waternet: certify.log uses r_fp(w,1,lambda_hat_E)",
      "r_fp(w,1,lambda_hat_E)" in log)
check("waternet: certify.log has no retired R_stat rows",
      "R_stat" not in log)

# lambda0 sweep: paper-notation header, and an era detector -- under the
# 1-norm normalization of eq. (6) the successful lambda0_final values sit
# well below the ~0.53 the retired 2-norm normalization produced here
with open("results/waternet/lambda0_sweep.csv") as fh:
    sweep_header = fh.readline().strip()
    sweep = list(csv.DictReader(fh, fieldnames=sweep_header.split(",")))
check("waternet sweep: columns use paper notation",
      "lambda_hat_E_inf" in sweep_header and "ynorm_final" not in sweep_header,
      f"got {sweep_header}")
l0 = [float(r["lambda0_final"]) for r in sweep
      if r["flag"] == "off" and r["status"] == "KKT_success"]
check("waternet sweep: lambda0 values are 1-norm era (all < 0.45)",
      len(l0) == 56 and max(l0) < 0.45,
      f"n={len(l0)}, max={max(l0) if l0 else 'NA'}")

# ----------------------------------------------------------------- problems --
names = [l.strip() for l in open("data/tasks_cutest_344.txt") if l.strip()]
meta = list(csv.DictReader(open("data/cutest_problems.csv")))
check("problem list has 344 entries", len(names) == 344, f"got {len(names)}")
check("metadata covers exactly the problem list",
      [r["problem"] for r in meta] == names,
      "cutest_problems.csv is out of step with tasks_cutest_344.txt")
check("metadata parsed for every problem",
      all(r["n"] != "NaN" for r in meta),
      f"{sum(r['n'] == 'NaN' for r in meta)} problems failed to load")
check("the benchmark cells cover the same problems",
      sorted(os.path.basename(f)[:-4]
             for f in glob.glob("results/cutest/raw_PG_scalar/*.csv")) == sorted(names))

# ------------------------------------------------------------- dead source --
# Every file in src/ must actually be loaded by the module; an orphan is dead
# code that no test can reach.
included = set()
for line in open("src/ISMFD.jl"):
    m = re.match(r'\s*include\("([^"]+)"\)', line)
    if m:
        included.add(m.group(1))
included.add("ISMFD.jl")
on_disk = {os.path.basename(f) for f in glob.glob("src/*.jl")}
check("every src/ file is included by the module", on_disk <= included,
      f"orphans: {sorted(on_disk - included)}")

# ------------------------------------------------------------------ verdict --
print()
if fails:
    print(f"{len(fails)} check(s) failed: " + ", ".join(fails))
    sys.exit(1)
print("all derived outputs are consistent with the raw data")
