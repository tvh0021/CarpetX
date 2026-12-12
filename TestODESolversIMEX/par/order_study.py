#!/usr/bin/env python3
"""Order study for TestODESolversIMEX through the real ODESolvers driver.

For every method and step count n this script writes a parameter file
(T = 1, dt = 1/n, 8 cells), runs it and compares the reported errors with
the reference JSON from research/decisions/gpu4/integrator-check/model_tests.py.
The study fails if any reference series is incomplete or any pair above the
round-off floor exceeds the relative tolerance.

    order_study.py --exe CACTUS_EXE --workdir DIR --reference model_tests.json
                   [--methods ARK436L2SA,IMEX32L] [--launcher "mpirun -np 1"]

--launcher is split on whitespace and prepended to "EXE PARFILE".
Results are written to DIR/results.json.
"""

import argparse
import json
import math
import os
import re
import shlex
import subprocess
import sys

LAMBDAS = [-1.0, -1e2, -1e4, -1e6, -1e8]
EPSILONS = [1.0, 1e-2, 1e-4, 1e-6, 1e-8]
SIGMAS = [0.0, 1.0, 1e1, 1e2, 1e3, 1e4, 1e6, 1e8]
NS_PR = [10, 20, 40, 80, 160, 320]
NS_BE = [20, 40, 80, 160, 320, 640]
RELATIVE_TOLERANCE = 1e-9
# These model states are O(1). Skip pairs within 100 double-precision epsilons.
ROUND_OFF_FLOOR = 100 * sys.float_info.epsilon
REF_NAME = {"ARK436L2SA": "ARK4(3)6L[2]SA", "IMEX32L": "IMEX32L",
            "IMEX42L": "IMEX42L"}


def pad8(values, fill):
    return list(values) + [fill] * (8 - len(values))


def parfile(method, n):
    arr = lambda name, vals: "\n".join(
        f"TestODESolversIMEX::{name}[{i}] = {v!r}" for i, v in enumerate(vals))
    return f"""ActiveThorns = "
    CarpetX
    IOUtil
    ODESolvers
    TestODESolversIMEX
"

Cactus::presync_mode = "mixed-error"
Cactus::cctk_itlast = {n}

CarpetX::xmin = 0
CarpetX::ymin = 0
CarpetX::zmin = 0
CarpetX::xmax = 8
CarpetX::ymax = 1
CarpetX::zmax = 1
CarpetX::ncells_x = 8
CarpetX::ncells_y = 1
CarpetX::ncells_z = 1
CarpetX::blocking_factor_x = 1
CarpetX::blocking_factor_y = 1
CarpetX::blocking_factor_z = 1
CarpetX::ghost_size = 0
CarpetX::boundary_x = "dirichlet"
CarpetX::boundary_y = "dirichlet"
CarpetX::boundary_z = "dirichlet"
CarpetX::boundary_upper_x = "dirichlet"
CarpetX::boundary_upper_y = "dirichlet"
CarpetX::boundary_upper_z = "dirichlet"

CarpetX::timestep_choice = "timestep"
CarpetX::timestep = {1.0 / n!r}

ODESolvers::method = "{method}"

{arr("pr_lambda", pad8(LAMBDAS, -1.0))}
{arr("kaps_eps", pad8(EPSILONS, 1.0))}
{arr("be_sigma", SIGMAS)}

IO::out_dir = $parfile
IO::out_every = 0
IO::parfile_write = no
CarpetX::out_metadata = no
"""


LINE = {
    "TIME": re.compile(r"RESULT TIME iteration=(\d+) dt=(\S+) t=(\S+)"),
    "PR": re.compile(r"RESULT PR cell=(\d+) lambda=\S+ err=(\S+)"),
    "KAPS": re.compile(r"RESULT KAPS cell=(\d+) eps=\S+ err_y1=(\S+) err_y2=(\S+)"),
    "BE": re.compile(r"RESULT BE (prep|unprep) cell=(\d+) sigma=\S+ err_B=(\S+) err_E=(\S+)"),
}


def run_one(args, method, n):
    tag = f"{method}_n{n}"
    path = os.path.join(args.workdir, tag + ".par")
    with open(path, "w") as fh:
        fh.write(parfile(method, n))
    cmd = shlex.split(args.launcher) + [args.exe, os.path.basename(path)]
    proc = subprocess.run(cmd, cwd=args.workdir, capture_output=True, text=True)
    with open(os.path.join(args.workdir, tag + ".out"), "w") as fh:
        fh.write(proc.stdout)
        fh.write(proc.stderr)
    if proc.returncode != 0:
        sys.exit(f"{tag}: exit status {proc.returncode}; see {tag}.out")
    res = {}
    for line in proc.stdout.splitlines():
        for key, rx in LINE.items():
            m = rx.search(line)
            if not m:
                continue
            g = m.groups()
            if key == "TIME":
                res["time"] = [int(g[0]), float(g[1]), float(g[2])]
            elif key == "PR":
                res[f"PR|{int(g[0])}"] = float(g[1])
            elif key == "KAPS":
                res[f"KAPS|{int(g[0])}|y1 stiff"] = float(g[1])
                res[f"KAPS|{int(g[0])}|y2 differential"] = float(g[2])
            else:
                res[f"BE|{g[0]}|{int(g[1])}|B"] = float(g[2])
                res[f"BE|{g[0]}|{int(g[1])}|E"] = float(g[3])
    if "time" not in res or res["time"][0] != n or abs(res["time"][2] - 1) > 1e-12:
        sys.exit(f"{tag}: missing or wrong RESULT TIME line: {res.get('time')}")
    return res


def orders(e):
    out = []
    for a, b in zip(e, e[1:]):
        out.append(math.log2(a / b) if a > 0 and b > 0 else float("nan"))
    return out


def series(method, runs):
    """Yield (reference key, ns, driver errors)."""
    pr = [runs[(method, n)] for n in NS_PR]
    be = [runs[(method, n)] for n in NS_BE]
    ref = REF_NAME[method]
    for i, lam in enumerate(LAMBDAS):
        yield f"PR|{lam:g}|{ref}", NS_PR, [r[f"PR|{i}"] for r in pr]
    for i, eps in enumerate(EPSILONS):
        for lab in ("y2 differential", "y1 stiff"):
            yield (f"KAPS|{eps:g}|{ref}|{lab}", NS_PR,
                   [r[f"KAPS|{i}|{lab}"] for r in pr])
    for prep in ("prep", "unprep"):
        for i, sigma in enumerate(SIGMAS):
            for lab in ("B", "E"):
                yield (f"BE|{prep}|{sigma:g}|{ref}|{lab}", NS_BE,
                       [r[f"BE|{prep}|{i}|{lab}"] for r in be])


def compare_errors(key, ns, driver, reference):
    if reference is None:
        return None, [f"{key}: missing reference series"]
    if not isinstance(reference, list) or len(reference) < len(driver):
        return None, [f"{key}: expected at least {len(driver)} reference errors"]

    differences, failures = [], []
    for i, (n, actual) in enumerate(zip(ns, driver)):
        expected = reference[i]
        if (not isinstance(expected, (float, int))
                or not math.isfinite(expected) or expected < 0
                or not math.isfinite(actual) or actual < 0):
            differences.append(None)
            failures.append(f"{key} n={n}: invalid errors {actual!r}, {expected!r}")
            continue
        delta = abs(actual - expected)
        relative = delta / expected if expected > 0 else None
        differences.append(relative)
        if max(actual, expected) > ROUND_OFF_FLOOR and delta > RELATIVE_TOLERANCE * expected:
            relative_str = f"{relative:.3e}" if relative is not None else "undefined"
            failures.append(
                f"{key} n={n}: driver {actual:.17e}, reference {expected:.17e}, "
                f"relative difference {relative_str}"
            )
    return differences, failures


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--methods", default="ARK436L2SA,IMEX32L")
    ap.add_argument("--launcher", default="mpirun -np 1")
    args = ap.parse_args()
    args.exe = os.path.abspath(args.exe)
    os.makedirs(args.workdir, exist_ok=True)
    methods = args.methods.split(",")
    with open(args.reference) as fh:
        ref = json.load(fh)
    if not isinstance(ref, dict):
        ap.error("--reference must contain a JSON object of error series")

    runs = {}
    for method in methods:
        for n in sorted(set(NS_PR + NS_BE)):
            runs[(method, n)] = run_one(args, method, n)

    out, failures = {}, []
    for method in methods:
        print(f"== {method}")
        for key, ns, e in series(method, runs):
            o = orders(e)
            r = ref.get(key)
            rel, problems = compare_errors(key, ns, e, r)
            failures.extend(problems)
            out[key] = {"ns": ns, "driver": e, "orders": o, "python": r,
                        "reldiff": rel}
            ostr = " ".join(f"{x:5.2f}" for x in o)
            max_rel = max((value for value in rel or [] if value is not None), default=None)
            rstr = f"  max reldiff {max_rel:.2e}" if max_rel is not None else ""
            print(f"  {key:<40s} e[0] {e[0]:.3e} e[-1] {e[-1]:.3e}  orders {ostr}{rstr}")
    with open(os.path.join(args.workdir, "results.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    gate = (f"T-model gate (relative tolerance {RELATIVE_TOLERANCE:.0e}, "
            f"round-off floor {ROUND_OFF_FLOOR:.3e})")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        sys.exit(f"{gate}: FAIL ({len(failures)} comparisons or series)")
    print(f"{gate}: PASS")


if __name__ == "__main__":
    main()
