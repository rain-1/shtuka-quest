import json
import numpy as np
from kappa_scan import primes_to,canonical_branches
P=np.array(primes_to(10000)[1:])
rows=json.load(open('cohort.json')); N=len(rows)
S=np.fromfile('status.bin',dtype=np.int8).reshape(len(P),N,4)
assert np.isin(S,[-1,0,1]).all()
flat=[tuple(pt) for row in rows for pt in row]
# Independent exact-Python recurrence for all curves at small primes and
# a sample at medium and large primes. Compare good/ordinary and zero status.
rng=np.random.default_rng(20261209)
for p in [3,5,7,11,17,29,97,251,997,4093,5003,7907,9973]:
    idx=np.arange(len(flat)) if p<100 else rng.choice(len(flat),64,replace=False)
    reference=canonical_branches([flat[i] for i in idx],p)
    assert np.array_equal([int(k==0) if st=='ordinary' else -1 for st,_,k in reference],
                          S[P==p].ravel()[idx]),p
case=S[:,:,:1];control=S[:,:,1:]
elig=(case>=0)&(control>=0)
L=(case==1)&elig;R=(control==1)&elig
D=(L.astype(float)-R).mean(axis=2)
def summary(mask):
    l,r=L[mask].sum(),R[mask].sum()
    print('range',P[mask][0],P[mask][-1],'eligible',elig[mask].sum(),'hits',l,r,
          'rr',round(l/r,4),'difference per case',round((l-r)/(3*N),5))
for mask in [P>0,P<=251,(P>251)&(P<=5000),P>5000,P>101,P>1000]:
    summary(mask)
diff=D.sum(axis=0);mu=diff.mean()
se=diff.std(ddof=1)/np.sqrt(N)
print('case SE, CI',se,mu-1.96*se,mu+1.96*se)
allok=elig.all(axis=2)
print('all 4 ordinary',allok.sum(),((case[:,:,0]==1)&allok).sum(),((control==1)&allok[:,:,None]).sum())
print('per control draw',L.sum(axis=(0,1)),R.sum(axis=(0,1)))
print('largest prime contributions',sorted(zip(D.sum(axis=1).round(3),P),key=lambda v:-abs(v[0]))[:12])
print('case heights', min(row[0][1] for row in rows),max(row[0][1] for row in rows))
print('max relative match gap',max(abs(d-c)/c for ((a,c),*controls) in rows for _,d in controls))
# Sensitivity to primes as shared clusters. Fit an exposure-weighted rate
# difference, with a sandwich variance over case and prime clusters.
E=elig.mean(axis=2); rate=D.sum()/E.sum(); U=D-rate*E
vc=N/(N-1)*np.square(U.sum(axis=0)).sum()
vp=len(P)/(len(P)-1)*np.square(U.sum(axis=1)).sum()
vcell=U.size/(U.size-1)*np.square(U).sum()
scale=E.sum()/N
se2=np.sqrt(max(0,vc+vp-vcell))/N
print('two-way sandwich, hit-difference scale',se2,mu-1.96*se2,mu+1.96*se2)
