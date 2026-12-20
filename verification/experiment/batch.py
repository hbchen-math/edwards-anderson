#!/usr/bin/env python3
"""Fixed blocks with distinct seeds. Existing completed blocks are skipped."""
import os,sys,subprocess,pathlib,time
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
threads=int(sys.argv[1]) if len(sys.argv)>1 else 7
Path('data').mkdir(exist_ok=True)
def sample(side,start,n):
    f=Path(f'data/L{side}_{start}.csv')
    if f.exists() and sum(1 for _ in open(f))==13*n+1:return
    tmp=f.with_suffix('.partial')
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC',time.gmtime()), side,start,n,flush=True)
    subprocess.run(['./sample',str(side),str(start),str(n),str(threads),str(tmp)],check=True)
    if sum(1 for _ in open(tmp))!=13*n+1:raise ValueError('incomplete output')
    tmp.replace(f)
for side in [16,24,32,48,64]:sample(side,0,40)
for side in [8,12]:sample(side,0,10000)
for stage in range(10):
    for side,total in [(16,20000),(24,20000),(32,14000),(48,8000),(64,4000)]:
        first=max(40,stage*total//10)
        sample(side,first,(stage+1)*total//10-first)
