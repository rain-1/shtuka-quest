"""Python 3.9+, SymPy. Exact arithmetic for the marked curve x(x-1)(x-9)."""
from functools import lru_cache
from itertools import count
from math import lcm
from sympy import Poly, symbols, primerange

x = symbols('x')
levels = (5, 11, 23)

def trace(q):
    residues = {u*u % q for u in range(1, q)}
    values = [u*(u-1)*(u-9) % q for u in range(q)]
    return sum(0 if v == 0 else (-1 if v in residues else 1) for v in values)

def projective_order(t, q, ell):
    # Characteristic polynomial X²-tX+q. At a double root, scalars have
    # discriminant divisible by ell² over Z_ell. Skip the ambiguous case.
    disc = t*t-4*q
    if disc % ell == 0:
        return ell if disc % (ell*ell) else None
    a,b = 0,1  # X^0 = a*X + b
    for n in count(1):
        a,b = (t*a+b) % ell, -q*a % ell
        if a == 0: return n

def orbit_witnesses():
    cycles, movers = {}, {}
    for q in primerange(7, 3000):
        if q in levels: continue
        t = trace(q)
        orders = [projective_order(t, q, p) for p in levels]
        for i,p in enumerate(levels):
            if pow((t*t-4*q)%p,p//2,p) == p-1:
                movers.setdefault(p, (q,t))
            if orders[i] == p and all(o is not None for o in orders):
                power = lcm(*(o for j,o in enumerate(orders) if i != j))
                if power % p: cycles.setdefault(p,(q,t,*orders,power))
        if len(cycles)==len(movers)==3: break
    assert len(cycles)==len(movers)==3
    return cycles,movers

@lru_cache(None)
def division(n,a2,a4,M):
    """psi_n, with its factor 2y removed when n is even, over Z[x]."""
    b2,b4,b8 = 4*a2,2*a4,-a4*a4
    def sub(n): return division(n,a2,a4,M)
    if n in (1,2): return Poly(1,x)
    if n == 3: return Poly(3*x**4+b2*x**3+3*b4*x**2+b8,x)
    if n == 4:
        return Poly(2*x**6+b2*x**5+5*b4*x**4+10*b8*x**2+b2*b8*x+b4*b8,x)
    m = n//2
    if n % 2:
        a = sub(m+2)*sub(m)**3
        b = sub(m-1)*sub(m+1)**3
        factor = 16*Poly(x**3+a2*x**2+a4*x,x)**2
        return (a*factor-b if m%2==0 else a-b*factor).trunc(M)
    return (sub(m)*(sub(m+2)*sub(m-1)**2-sub(m-2)*sub(m+1)**2)).trunc(M)

def mul(a,b):
    v=[0]*(len(a)+len(b)-1)
    for i,s in enumerate(a):
        for j,t in enumerate(b): v[i+j] += s*t
    return v

def kernel(p,k,a2=-10,a4=9):
    # Coefficients low to high. Reverse psi_p so connected points are at T=0.
    M=p**k; m=(p-1)//2
    A=[int(s) for s in division(p,a2,a4,M).all_coeffs()]
    A=[v*pow(A[-1],-1,M)%M for v in A]
    H=[0]*m+[1]; U=[v%p for v in A[m:]]
    assert all(v%p==0 for v in A[:m]) and U[0]%p
    modulus=p
    while modulus < M:
        product=mul(H,U)
        assert len(product)==len(A) and all((a-b)%modulus==0 for a,b in zip(A,product))
        err=[((a-b)//modulus)%p for a,b in zip(A,product)]
        # err = dH * (U mod p) + T^m * dU in F_p[T].
        dH=[]
        for i in range(m):
            known=sum(dH[j]*U[i-j] for j in range(i))
            dH.append((err[i]-known)*pow(U[0],-1,p)%p)
        v=mul(dH,U)+[0]
        dU=[(err[i]-v[i])%p for i in range(m,len(err))]
        H=[h+modulus*d for h,d in zip(H,dH+[0])]
        U=[u+modulus*d for u,d in zip(U,dU)]
        modulus*=p
        assert all((a-b)%modulus==0 for a,b in zip(A,mul(H,U)))
    return H

def value(c,r,M):
    s=0
    for a in reversed(c): s=(s*r+a)%M
    return s

def quotient(p,k):
    M=p**k
    D=kernel(p,k)[::-1]   # product over one point per ± pair of (1-z/x_Q)
    return pow(9,-p,M)*pow(value(D,9,M)*pow(value(D,1,M),-1,M),4,M)%M

def step(p,k,v):
    M=p**k
    D=kernel(p,k,-(1+v),v)[::-1]
    return pow(v,p,M)*pow(value(D,1,M)*pow(value(D,v,M),-1,M),4,M)%M

def cm_parameter(p,k):
    # At 5 the marked CM lift is -1 exactly. At 11 and 23 use the
    # factor of j(lambda)+3375 vanishing at lambda = 1/9 mod p.
    if p==5: return p**k-1
    a,b,c = {11:(16,-1,1),23:(1,-1,16)}[p]
    v=pow(9,-1,p)
    for j in range(2,k+1):
        M=p**j
        v=(v-(a*v*v+b*v+c)*pow(2*a*v+b,-1,M))%M
    return v

if __name__=='__main__':
    assert [trace(p) for p in levels]==[-2,4,-8]
    cycles,movers=orbit_witnesses()
    print('ell : (q, trace, orders at 5/11/23, isolating power), (q, trace with no fixed line)')
    for ell in levels: print(ell,cycles[ell],movers[ell])
    print('p, input mod p², quotient mod p², quotient mod p³, reciprocal connected kernel mod p² (constant first)')
    for p,expected in zip(levels,(24,71,432)):
        first=quotient(p,2);second=quotient(p,3)
        assert first==expected==second%(p*p)
        print(p,pow(9,-1,p*p),first,second,kernel(p,2))
    print('p, iterates from 1/9 mod p^4, independent CM value')
    for p in levels:
        k=4; M=p**k; seq=[pow(9,-1,M)]; cm=cm_parameter(p,k)
        for i in range(1,k+1):
            u=step(p,k,seq[-1]);seq.append(u)
            assert (u-cm)%p**min(k,i+1)==0
        assert seq[-1]==seq[-2]==cm
        print(p,seq,cm)
