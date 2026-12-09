import json, sys, math
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from kappa_scan import canonical_branches, primes_to
import numpy as np
A=json.load(open(ROOT / 'kappa-scan.json'))
case=[tuple(r['case']) for r in A['pairs']]; ctrl=[tuple(r['control']) for r in A['pairs']]
pts=case+ctrl; n=len(case)
R=range(-6,7)
cnt={g:{r:0 for r in R} for g in ('case','ctrl')}
expc={'case':0.,'ctrl':0.}
u={'case':[], 'ctrl':[]}
ss={'case':0,'ctrl':0}; tot={'case':0,'ctrl':0}
for p in primes_to(5000)[1:]:
    res=canonical_branches(pts,p)
    for i,(st,phi,k) in enumerate(res):
        g='case' if i<n else 'ctrl'
        if st=='bad': continue
        tot[g]+=1
        if st=='supersingular': ss[g]+=1; continue
        if p>13:
            expc[g]+=1/p
            kk=k if k<=p//2 else k-p
            if kk in cnt[g]: cnt[g][kk]+=1
        if p>100: u[g].append((k+0.5)/p)
for g in ('case','ctrl'):
    print(g,'ordinary-prime expectation per residue (p>13): %.1f'%expc[g])
    print('  counts kappa=r, r=-6..6:',[cnt[g][r] for r in R])
    x=np.sort(np.array(u[g])); m=len(x)
    D=max(np.max(np.arange(1,m+1)/m-x),np.max(x-np.arange(m)/m))
    print('  KS uniformity of kappa/p (p>100): n=%d D=%.5f  sqrt(n)D=%.3f'%(m,D,math.sqrt(m)*D))
    print('  supersingular fraction %.4f'%(ss[g]/tot[g]))
