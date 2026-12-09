"""Rank > 1 toy: the lattice M_k(Z) of level-one forms with integral q-expansion, read through jets at tau = i.

J[j][n] = (Maass-Shimura derivative)^{2n} f_j (i), in units of the period, for a Z-basis f_j = E4^(k/4-3j) Delta^j.
For each prime p we compute the p-adic elementary divisors of the d x N matrix J.
Usage: python3 lattice.py k N
"""
import sys, pickle
from fractions import Fraction as F
from ek import D, pmul, val

k = int(sys.argv[1]) if len(sys.argv) > 1 else 120
N = int(sys.argv[2]) if len(sys.argv) > 2 else 30
assert k % 12 == 0
d = k//12 + 1
Q = {(0, 1, 0): F(1)}
Delta = {(0, 3, 0): F(1, 1728), (0, 0, 2): F(-1, 1728)}
def ppow(u, n):
    r = {(0, 0, 0): F(1)}
    for _ in range(n): r = pmul(r, u)
    return r
J = []
for j in range(d):
    u = pmul(ppow(Q, k//4 - 3*j), ppow(Delta, j))
    row = []
    for n in range(2*N):
        if n % 2 == 0:
            t = (k + 2*n)//4
            row.append(u.get((0, t, 0), F(0)) * 3**t)      # E4(i) = 3 (varpi/pi)^4 ; powers of -4 dropped
        u = D(u)
    J.append(row)
    print("row", j, "done", file=sys.stderr)
pickle.dump((k, N, J), open(f'J_{k}_{N}.pkl', 'wb'))

def elem_divs(M, p):
    M = [r[:] for r in M]; out = []
    rows, cols = len(M), len(M[0])
    for s in range(rows):
        best = None
        for i in range(s, rows):
            for c in range(s, cols):
                if M[i][c] != 0:
                    v = val(M[i][c], p)
                    if best is None or v < best[0]: best = (v, i, c)
        if best is None: break
        v, i, c = best; out.append(v)
        M[s], M[i] = M[i], M[s]
        for r in M: r[s], r[c] = r[c], r[s]
        for i in range(s+1, rows):
            if M[i][s] != 0:
                f = M[i][s]/M[s][s]
                M[i] = [x - f*y for x, y in zip(M[i], M[s])]
    return out

def fact_sum(p, n):  # v_p(n!)
    s = 0
    while n: n //= p; s += n
    return s
print(f"k={k}, d={d} forms, jets of order 0,2,..,{2*N-2}")
for p in [5, 13, 17, 29, 37, 41, 7, 11, 19, 23, 31, 43]:
    e = elem_divs(J, p)
    print(f"p={p:2d} ({'split' if p%4==1 else 'inert'}): total {sum(e):4d}  divisors {e}")
