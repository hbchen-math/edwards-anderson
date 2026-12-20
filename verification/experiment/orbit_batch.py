#!/usr/bin/env python3
import os,sys,subprocess
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
out=Path("orbit_data");out.mkdir(exist_ok=True)
threads=int(sys.argv[1]) if len(sys.argv)>1 else 3
for side,n in [(8,8000),(16,6000),(24,4000),(32,2000),(48,1000),(64,500)]:
    f=out/f"L{side}.csv"
    subprocess.run(['./orbit',str(side),'0',str(n),str(threads),str(f)],check=True)
    assert len(f.read_text().splitlines())==n+1
