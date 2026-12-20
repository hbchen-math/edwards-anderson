"""Reproduce the planar tables and test the samplers in a temporary directory."""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1] / "latex" / "papers" / "EA_reflection_tests.tex"


def restore(work):
    """Match each batch to a manifest row before writing it to disk."""
    batches = {}
    for row in (HERE / "trials.tsv").read_text().splitlines()[1:]:
        name, count, program, *args = row.split("\t")
        path = Path(name)
        if (len(path.parts) != 2 or path.is_absolute() or ".." in path.parts
                or str(path) != name or path.suffix != ".txt" or name in batches):
            raise ValueError(f"Invalid or duplicate manifest path {name!r}")
        batches[name] = (int(count), program)
    total = len(batches)
    for archive in sorted((HERE / "records").glob("*.zip")):
        with ZipFile(archive) as z:
            for entry in z.infolist():
                name = entry.filename
                if name not in batches:
                    raise ValueError(f"Unexpected or duplicate batch {name!r}")
                expected, program = batches.pop(name)
                data = z.read(entry)
                # Graph trials start with S, followed by zero or more E records.
                if program in {"normal", "cycles"}:
                    count = data.count(b"\nS ") + int(data.startswith(b"S "))
                else:
                    count = data.count(b"\n")
                if count != expected:
                    raise ValueError(f"{name} contains {count} trials, expected {expected}")
                dest = work / name
                dest.parent.mkdir(exist_ok=True)
                dest.write_bytes(data)
    if batches:
        raise ValueError(f"Missing batches {sorted(batches)}")
    print(f"Verified {total} batch files and their trial counts.", flush=True)


def tables(path):
    return re.findall(r"\\begin\{tabular\}.*?\\end\{tabular\}", path.read_text(), re.S)


def reduce_records(work):
    restore(work)
    source = work / PAPER.name
    shutil.copyfile(PAPER, source)
    subprocess.run(["bash", "rebuild.sh", "summary"], cwd=work, check=True)
    expected = sorted((HERE / "results").glob("*_stats.txt"))
    if len(expected) != 8:
        raise ValueError("Expected eight summary files")
    for saved in expected:
        if saved.read_bytes() != (work / saved.name).read_bytes():
            raise ValueError(f"Summary mismatch in {saved.name}")
    generated = tables(source)
    if len(generated) != 4 or generated != tables(PAPER):
        raise ValueError(f"Table mismatch in {PAPER.name}")
    print("All eight summaries and all four tables match.", flush=True)


def test_samplers(work):
    for script in ("verify.py", "check_quantiles.py"):
        subprocess.run([sys.executable, script], cwd=work, check=True)
    subprocess.run(["g++", "-O3", "-std=c++17", "-march=native", "dual.cpp", "-o", "dual"],
                   cwd=work, check=True)
    trial = subprocess.run(["./dual", "6", "6", "10", "2751906", "0.8"], cwd=work,
                           stdout=subprocess.PIPE, check=True)
    if len(trial.stdout.splitlines()) != 10:
        raise ValueError("Unexpected number of paired observations")
    print("Paired sampler smoke test passed.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", default="all", choices=["all", "tables", "tests"])
    args = parser.parse_args()
    os.environ.pop("PYTHONOPTIMIZE", None)
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "run"
        shutil.copytree(HERE / "src", work)
        shutil.copyfile(HERE / "trials.tsv", work / "trials.tsv")
        if args.mode in {"all", "tables"}:
            reduce_records(work)
        if args.mode in {"all", "tests"}:
            test_samplers(work)


if __name__ == "__main__":
    main()
