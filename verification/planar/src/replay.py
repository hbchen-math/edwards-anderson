"""Use only settings and seeds recorded at the data freeze. Keep completed runs."""
from pathlib import Path
from subprocess import run
import os
os.chdir(Path(__file__).resolve().parent)
for line in Path('trials.tsv').read_text().splitlines()[1:]:
    name,n,prog,*args=line.split()
    path=Path(name)
    if path.exists():continue
    with path.with_suffix('.tmp').open('w') as f:
        run(['./'+prog,*args],stdout=f,check=True)
    path.with_suffix('.tmp').rename(path)
    print(path,n,flush=True)
