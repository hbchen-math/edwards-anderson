#!/usr/bin/env python3
"""Rebuild sampled planes using the expensive all-pairs dual verifier.
Matches the production sample rows byte for byte in the same C++ environment."""
import argparse,gzip,io,os,subprocess,tempfile
from pathlib import Path
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--quick", action="store_true", help="check just the first plane at each side")
parser.add_argument("--threads", type=int, default=1, help="number of solver threads (default 1)")
args = parser.parse_args()
if args.threads < 1:
    parser.error("Use at least one thread")
os.chdir(Path(__file__).resolve().parent)
with tempfile.TemporaryDirectory() as tmp:
    td=Path(tmp)
    code=Path("solver.hpp").read_text()
    if code.count("cost=b.verify();") != 1:
        raise RuntimeError("The solver changed. Check the insertion point for full_verify.")
    code=code.replace("cost=b.verify();","cost=b.verify(); full_verify(b,cost);")
    (td/"solver.hpp").write_text(code.rsplit("};",1)[0]+Path("full_verify.inc").read_text()+"\n};\n")
    (td/"sample.cpp").write_bytes(Path("sample.cpp").read_bytes())
    subprocess.run(["g++","-O3","-std=c++17","-fopenmp","sample.cpp","-o","verify"],cwd=td,check=True)
    archive=Path("observations.csv.gz")
    for side,n in [(8,400),(12,300),(16,200),(24,100),(32,60),(48,20),(64,10)]:
        if args.quick:
            n = 1
        subprocess.run([str(td/"verify"),str(side),"0",str(n),str(args.threads),str(td/"subset.csv")],check=True)
        count=13*n
        if archive.exists():
            f=gzip.open(archive,'rb')
        else:
            fs=sorted(Path("data").glob(f'L{side}_*.csv'),key=lambda p:int(p.stem.split('_')[1]))
            f=io.BytesIO(b"header\n"+b"".join(b"".join(p.read_bytes().splitlines(True)[1:]) for p in fs))
        with f, open(td/"subset.csv","rb") as g:
            next(f)
            next(g)
            prefix=f"{side},".encode()
            for line in f:
                if not line.startswith(prefix):continue
                if line!=next(g):raise ValueError(f"sample disagreement at {line}")
                count-=1
                if count==0:break
            if count or g.read():
                raise ValueError(f"Incomplete comparison for L={side}")
        print(f"matched {n} production planes at L={side}, {14*n} full checks",flush=True)
