"""Determinants of blocks of Eisenstein-Kronecker numbers: do they keep the inert/split asymmetry and lose the big primes?"""
import pickle
from fractions import Fraction as F
from math import log
from ek import val
tab = pickle.load(open('tab.pkl', 'rb'))
def det(M):
    M = [r[:] for r in M]; n = len(M); d = F(1)
    for s in range(n):
        piv = next((i for i in range(s, n) if M[i][s] != 0), None)
        if piv is None: return F(0)
        if piv != s: M[s], M[piv] = M[piv], M[s]; d = -d
        d *= M[s][s]
        for i in range(s+1, n):
            f = M[i][s]/M[s][s]
            M[i] = [x - f*y for x, y in zip(M[i], M[s])]
    return d
primes = [p for p in range(3, 400) if all(p % q for q in range(2, int(p**.5)+1))]
def report(name, As, Bs):
    M = [[tab[(a, b)] for b in Bs] for a in As]
    x = det(M)
    tot = log(abs(x.numerator)) - log(x.denominator)
    B = max(Bs)
    i = {p: val(x, p) for p in primes if p % 4 == 3 and p <= B and val(x, p)}
    s = {p: val(x, p) for p in primes if p % 4 == 1 and p <= B and val(x, p)}
    small = sum(v*log(p) for p, v in {**i, **s}.items()) + val(x, 2)*log(2)
    diag = sum(log(abs(M[j][j].numerator)) - log(M[j][j].denominator) for j in range(len(M)))
    print(f"{name}: log|det| = {tot:8.1f} (diagonal product {diag:8.1f}); primes > {B}: {tot-small:8.1f}")
    print("   inert:", i); print("   split:", s)
for r in (3, 5, 7):
    As = [4*j for j in range(r)]
    report(f"a in {As}, b = 28+4j   ", As, [28 + 4*j for j in range(r)])
    report(f"a in {As}, b = 100+4j  ", As, [100 + 4*j for j in range(r)])
    report(f"a in {As}, b = 64+16j  ", As, [64 + 16*j for j in range(r)])
