"""Generate an outcome-blind, non-exhaustive pool with two low-radical components."""
import itertools, math, json, random
import numpy as np
from sympy import primerange, factorint
from functools import lru_cache
from collections import Counter
from kappa_scan import primes_to
limit=10**13
primes=primes_to(97)
def smooth(n,r,start):
    yield n,r
    for i in range(start,len(primes)):
        p=primes[i]
        if p*r>240: break
        m=n*p
        while m<=limit:
            yield from smooth(m,r*p,i+1)
            m*=p
V=sorted(smooth(1,1,0))
@lru_cache(None)
def fac(n): return tuple(factorint(int(n)))
def radical(n):return math.prod(fac(n))
def support(a,c):
    # For odd divisors of a*b*c the numerator of j is a unit.
    # At 2 v2(j)=8-2*v2(abc) for a primitive triple.
    b=c-a; even=next(x for x in (a,b,c) if x%2==0)
    s=set(fac(a)+fac(b)+fac(c)); s.discard(2)
    if even%32==0:s.add(2)
    return tuple(sorted(s))
def make():
    v=np.array([x for x,r in V],dtype='int64')
    rv=np.array([r for x,r in V])
    hits=set()
    for u,ru in V:
        if ru>35:continue
        keep=np.gcd(ru,rv)==1
        for sign in [1,-1]:
            w=np.abs(v+sign*u)
            good=keep&(w>0)&(w<=limit)
            vv,ww,rr=v[good],w[good],rv[good]
            rest=ww.copy(); bound=np.ones_like(rest)
            for p in primes:
                ix=np.flatnonzero(rest%p==0); bound[ix]*=p
                while ix.size:
                    rest[ix]//=p;ix=ix[rest[ix]%p==0]
            cc=np.maximum(np.maximum(u,vv),ww)
            ok=np.log(bound)+np.log(rest)+np.log(rr)+math.log(ru)<=5/6*np.log(cc)+1e-10
            for v0,w0,c0 in zip(vv[ok],ww[ok],cc[ok]):
                a,c=int(min(u,v0,w0)),int(c0)
                if (radical(a)*radical(c-a)*radical(c))**6<=c**5:hits.add((a,c))
    return hits
if __name__=='__main__':
    hits=make()
    old={tuple(r['case']) for r in json.load(open('../../kappa-scan.json'))['pairs']}
    # Reserve all pilot supports for a fresh replication. Require disjoint
    # denominator-prime supports as signatures (different sets, overlap allowed).
    used={support(*pt) for pt in old}; rows=[]
    for a,c in sorted(hits,key=lambda pt:(pt[1],pt[0])):
        s=support(a,c)
        if s in used:continue
        used.add(s);rows.append([(a,c)])
        if len(rows)==615:break
    assert len(rows)==615,(len(hits),len(rows))
    rng=random.Random(20261209)
    for row in rows:
        a,c=row[0]; radius=max(2,c//100)
        for _ in range(3):
            for tries in itertools.count():
                if tries and tries%200==0:radius*=2
                d=rng.randint(max(2*a+1,c-radius),c+radius)
                if math.gcd(a,d)!=1 or radical(a)*radical(d-a)*radical(d)<=d:continue
                s=support(a,d)
                if s in used: continue
                used.add(s);row.append((a,d));break
    json.dump(rows,open('cohort.json','w'))
    print(len(hits),len(rows),rows[-1],flush=True)
