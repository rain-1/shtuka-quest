"""Toy A on sublattices: forms vanishing to order >= j0 at the cusp, read through the first M even jets at tau = i."""
import sys, pickle
from ek import val
k, N, J = pickle.load(open(sys.argv[1], 'rb'))
d = len(J)

def elem_divs(M, p):
    M = [r[:] for r in M]; out = []
    rows, cols = len(M), len(M[0])
    for s in range(min(rows, cols)):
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
def vf(p, n):
    s = 0
    while n: n //= p; s += n
    return s
primes = [5, 13, 17, 29, 37, 41, 53, 61, 7, 11, 19, 23, 31, 43, 47, 59]
print(f"k={k}, d={d}; total valuation of the lattice (rows j>=j0, first M even jets), minus the full-lattice value sum v_p((2j)!) over the same number of divisors")
for j0 in sorted(set([0, d//4, d//2, 3*d//4])):
    for M in sorted(set([d - j0, d, N])):
        if M < d - j0: continue
        line = []
        for p in primes:
            e = elem_divs([r[:M] for r in J[j0:]], p)
            base = sum(vf(p, 2*j) for j in range(len(e)))
            line.append(f"{p}{'s' if p%4==1 else 'i'}:{sum(e)-base:+d}")
        print(f"j0={j0:2d} M={M:2d} rank={d-j0:2d} | " + ' '.join(line))
print("\ndetail (divisors), j0 = d//2, M = N")
for p in primes:
    print(p, 'split' if p % 4 == 1 else 'inert', elem_divs([r[:N] for r in J[d//2:]], p))
