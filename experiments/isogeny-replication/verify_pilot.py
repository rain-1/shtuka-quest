import json,subprocess,tempfile
from pathlib import Path
import numpy as np
from kappa_scan import primes_to
ds=[json.load(open(Path('../..') / f)) for f in ['kappa-scan.json','kappa-followup.json']]
pts=[r[t] for r in ds[0]['pairs'] for t in ('case','control')]
with tempfile.TemporaryDirectory() as td:
    subprocess.run([str(Path('scan').resolve())],cwd=td,input=''.join(f'{a} {c}\n' for a,c in pts),text=True,check=True)
    data=np.fromfile(Path(td)/'status.bin',dtype=np.int8).reshape(-1,len(pts)//2,2)
ps=np.array(primes_to(10000)[1:])
for d in ds:
    mask=(ps>=d['prime_start'])&(ps<=d['prime_limit']); s=data[mask]
    ok=(s>=0).all(axis=2)
    for i,row in enumerate(d['pairs']):
        assert ok[:,i].sum()==row['eligible']
        for k,t in enumerate(('case','control')):
            assert ps[mask][ok[:,i]&(s[:,i,k]==1)].tolist()==row[t+'_hits']
print('Both pilot scans reproduced for every row, eligible count, and hit prime.')
