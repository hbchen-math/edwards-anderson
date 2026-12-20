#!/usr/bin/env python3
"""Run selected EA calculations with assertions enabled in a temporary directory."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
CHECKS = ROOT / "checks"

# Within a group, run in the order shown. The reverse calculation consumes
# the two moment tables produced by independent_diag.py in the same directory.
GROUPS = {
    "chains": ("diag_chains",),
    "angle": ("diagonal_check",),
    "cut": ("verify_cut",),
    "star": ("check_star", "verify_terminal_refinement", "verify_star_gradient"),
    "overlap": ("verify_overlap", "stars_check_angular"),
    "diagonal": ("verify_diagonal_stars",),
    "reverse": ("independent_diag", "diagonal_recheck"),
    "graphs": ("round2_check_small_graph", "r14_checks"),
    "pressure": ("cycle_sanity", "check_coupled_trial", "check_tilted_identities"),
}
QUICK = ("chains", "angle")
DIAGNOSTICS = ("graphs", "pressure")
DEFAULT = tuple(group for group in GROUPS if group not in DIAGNOSTICS)


def check_tables(env):
    """Regenerate published tables without writing into the repository."""
    source = ROOT / "experiment"
    inputs = ["observations", "rectangles", "collars", "orbits"]
    csv_names = ["intervals", "half", "profiles", "effects", "bands"]
    rows = ["band", "collar", "far", "half", "mixed", "orbit", "position", "slope"]
    targets = (["results/" + name + ".csv" for name in csv_names]
               + [name + "_rows.tex" for name in rows] + ["facts.tex"])
    with tempfile.TemporaryDirectory(prefix="ea-data-") as directory:
        work = Path(directory)
        for name in inputs:
            shutil.copyfile(source / (name + ".csv.gz"), work / (name + ".csv.gz"))
        for script in ["analyze.py", "tables.py"]:
            shutil.copyfile(source / script, work / script)
            subprocess.run([sys.executable, "-B", script], cwd=work, env=env, check=True)
        changed = [name for name in targets
                   if (source / name).read_bytes() != (work / name).read_bytes()]
        if changed:
            print("Table discrepancies in " + ", ".join(changed), file=sys.stderr)
            return 1
        print("Matched five CSV tables and nine LaTeX inputs byte for byte.")
        return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_const", dest="groups", const=QUICK,
                      help="run the two standard-library checks")
    mode.add_argument("--diagnostics", action="store_const", dest="groups", const=DIAGNOSTICS,
                      help="run only the floating-point examples")
    mode.add_argument("--only", nargs="+", choices=GROUPS, dest="groups",
                      help="run selected groups in the given order")
    mode.add_argument("--list", action="store_true", help="list the groups and exit")
    mode.add_argument("--tables", action="store_true",
                      help="regenerate the experimental tables and compare them byte for byte")
    args = parser.parse_args()
    if args.list:
        for group, programs in GROUPS.items():
            kind = "diagnostic" if group in DIAGNOSTICS else "default"
            if group in QUICK:
                kind += ", quick"
            print(f"{group:10} {kind:15}", " ".join(p + ".py" for p in programs))
        return 0
    if not __debug__:
        parser.error("Enable Python assertions. Remove -O and unset PYTHONOPTIMIZE.")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE", None)
    if args.tables:
        return check_tables(env)
    count = 0
    for group in args.groups or DEFAULT:
        with tempfile.TemporaryDirectory(prefix="ea-") as directory:
            for name in GROUPS[group]:
                src = CHECKS / (name + ".py")
                print(f"\n[{group}] {src.name}", flush=True)
                start = time.perf_counter()
                result = subprocess.run([sys.executable, "-B", str(src)], cwd=directory, env=env)
                if result.returncode:
                    print(f"Failed on {src.name}", file=sys.stderr)
                    return 1
                count += 1
                print(f"Completed in {time.perf_counter() - start:.1f} s", flush=True)
    print(f"\nCompleted {count} programs.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
