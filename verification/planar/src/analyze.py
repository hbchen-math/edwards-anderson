from pathlib import Path
import subprocess,os
here=Path(__file__).resolve().parent
os.chdir(here)
subprocess.run(['g++','-O3','-std=c++17','stats.cpp','-o','stats'],check=True)
command=['./stats']
for p in sorted(Path('graph').glob('g*.txt')):
    r,w=p.stem[1:].split('_')
    command.extend((r,w,str(p)))
more=[]
for p in sorted(Path('ext').glob('*.txt')):
    r,w,n,seed=p.stem.split('_')
    command.extend((r,w,str(p)))
    more.append(f'{r} {w} {n} {seed}')
Path('ext/manifest').write_text('\n'.join(more)+'\n')
with open('graph_stats.txt','w') as f:subprocess.run(command,check=True,stdout=f)
with open('sector_stats.txt','w') as f:subprocess.run(['python3','sum.py'],check=True,stdout=f)
