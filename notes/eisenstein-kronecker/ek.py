"""Eisenstein-Kronecker numbers of Z[i] in exact arithmetic.

e*(a,b) = sum over nonzero l in Z[i] of conj(l)^a / l^b   (b > a + 2, 4 | a + b)
c(a,b)  = pi^a e*(a,b) / varpi^(a+b)  is rational (Damerell); varpi = 2.62205755... (lemniscate).
L(a,b)  = (b-1)! c(a,b).   For a = 0 these are Hurwitz numbers up to 2^b/b.

Method: Ramanujan's derivation on Q[P,Q,R] = Q[E2,E4,E6]; the Maass-Shimura operator acts by the
same formulas on Q[E2*,E4,E6], and at tau = i one has E2* = E6 = 0, E4 = 3 (varpi/pi)^4.
"""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache

def padd(u, v, c=1):
    for k, x in v.items():
        y = u.get(k, 0) + c*x
        if y: u[k] = y
        else: u.pop(k, None)
    return u

def pmul(u, v):
    w = {}
    for (i, j, k), x in u.items():
        for (l, m, n), y in v.items():
            key = (i+l, j+m, k+n); w[key] = w.get(key, 0) + x*y
    return {k: x for k, x in w.items() if x}

def D(u):
    """q d/dq: DP=(P^2-Q)/12, DQ=(PQ-R)/3, DR=(PR-Q^2)/2."""
    w = {}
    def add(key, x):
        y = w.get(key, 0) + x
        if y: w[key] = y
        else: w.pop(key, None)
    for (i, j, k), x in u.items():
        if i:
            add((i+1, j, k), x*i/12); add((i-1, j+1, k), -x*i/12)
        if j:
            add((i+1, j, k), x*j/3); add((i, j-1, k+1), -x*j/3)
        if k:
            add((i+1, j, k), x*k/2); add((i, j+2, k-1), -x*k/2)
    return w

@lru_cache(None)
def gamma(n):
    """G_{2n}/pi^{2n} as a polynomial in Q, R."""
    if n == 2: return {(0, 1, 0): F(1, 45)}
    if n == 3: return {(0, 0, 1): F(2, 945)}
    s = {}
    for p in range(2, n-1):
        q = n - p
        padd(s, pmul(gamma(p), gamma(q)), F(3*(2*p-1)*(2*q-1), (n-3)*(2*n+1)*(2*n-1)))
    return s

def c(a, b):
    assert (a + b) % 4 == 0 and b - a >= 4
    u = dict(gamma((b - a)//2))
    for _ in range(a): u = D(u)
    t = (a + b)//4
    r = u.get((0, t, 0), F(0))
    return F((-4)**a * factorial(b-a-1), factorial(b-1)) * 3**t * r

def L(a, b): return factorial(b-1) * c(a, b)

def val(x, p):
    if x == 0: return None
    n, d, v = abs(x.numerator), x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

if __name__ == "__main__":
    # Hurwitz numbers: H_n = b L(0,b) / 2^b, b = 4n
    H = [F(4*n) * L(0, 4*n) / 2**(4*n) for n in range(1, 6)]
    print("Hurwitz:", H)
    assert H[:4] == [F(1, 10), F(3, 10), F(567, 130), F(43659, 170)]
    import mpmath as mp
    mp.mp.dps = 30
    varpi = mp.gamma(0.25)**2 / (2*mp.sqrt(2*mp.pi))
    for a, b in [(1, 7), (2, 10), (3, 9)]:
        s = mp.mpf(0)
        Rr = 400
        for m in range(-Rr, Rr+1):
            for n in range(-Rr, Rr+1):
                if m or n:
                    l = mp.mpc(m, n); s += mp.conj(l)**a / l**b
        print(a, b, "lattice sum", mp.nstr(s.real, 12), " exact", mp.nstr(mp.mpf(c(a, b).numerator)/c(a, b).denominator * varpi**(a+b)/mp.pi**a, 12), c(a, b))
