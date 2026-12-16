"""Run disjoint, exhaustive Buckygen res/mod partitions. No IPR restriction."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess, sys, time, os
n, parts, jobs = map(int,sys.argv[1:])
assert n%2==0 and 20<=n<=240 and 1<=jobs<=parts
v=n//2+2
exe=Path("census.exe" if os.name=="nt" else "census").resolve()
start=time.monotonic()
def run(i):
    base=f"part-{v}-{i}-{parts}"
    with open(base+".txt","w") as out,open(base+".log","w") as log:
        subprocess.run([str(exe),"-u","-S12",str(v),f"{i}/{parts}"],stdout=out,stderr=log,check=True)
    print(i,round(time.monotonic()-start,1),flush=True)
with ThreadPoolExecutor(jobs) as pool:
    list(pool.map(run,range(parts)))
