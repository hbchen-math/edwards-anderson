#!/usr/bin/env python3
from pathlib import Path
import os,sys,subprocess,time
os.chdir(Path(__file__).resolve().parent)
Path("rect").mkdir(exist_ok=True)
runs={16:10000,24:10000,32:10000,48:6000,64:4000}
for stage in range(20):
    for L,N in runs.items():
        first=stage*N//20
        n=(stage+1)*N//20-first
        f=Path(f'rect/L{L}_{first}.csv')
        if f.exists() and sum(1 for _ in open(f))==n+1:continue
        tmp=f.with_suffix('.partial')
        if len(sys.argv)>1:threads=int(sys.argv[1])
        else:threads=8 if Path("data/L64_3600.csv").exists() else 2
        print(time.strftime('%Y-%m-%d %H:%M:%S UTC',time.gmtime()), L,first,n,threads,flush=True)
        subprocess.run(['./rectangle',str(L),str(first),str(n),str(threads),str(tmp)],check=True)
        if sum(1 for _ in open(tmp))!=n+1:raise ValueError("incomplete output")
        tmp.replace(f)
