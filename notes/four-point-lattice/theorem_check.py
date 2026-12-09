"""Checks for the theorem in README.md: determinantal divisors of the collision block vs hook-content numbers."""
from fractions import Fraction as F
from math import comb
from block import block
from lattice4 import elem_divs, val

def S(k, r):
    """s_{(k^k)}(1^r) = prod over the k x k square of (r + content)/hook."""
    x = F(1)
    for i in range(1, k+1):
        for j in range(1, k+1):
            x *= F(r + j - i, i + j - 1)
    assert x.denominator == 1
    return x.numerator

def det_int(M):
    M = [[F(x) for x in r] for r in M]; n = len(M); d = F(1)
    for s in range(n):
        p = next((i for i in range(s, n) if M[i][s] != 0), None)
        if p is None: return 0
        if p != s: M[s], M[p] = M[p], M[s]; d = -d
        d *= M[s][s]
        for i in range(s+1, n):
            f = M[i][s]/M[s][s]; M[i] = [a - f*b for a, b in zip(M[i], M[s])]
    return int(d)

# (a) corner minor = S(k, r)
for r in range(1, 10):
    for k in range(1, r+1):
        corner = [[comb(r, r-k+i-j) if 0 <= r-k+i-j <= r else 0 for j in range(k)] for i in range(k)]
        assert abs(det_int(corner)) == S(k, r), (r, k)
print("(a) corner minor equals the hook-content number: r <= 9, all k")
# (b) k^2 h <= d_k <= k^2 h + v_p(S_k(r)), equality on the left iff p does not divide S_k(r); e_1 = h + v_p(r); sum = r^2 h
cases = stair = 0
for p in (2, 3, 5, 7, 11, 13):
    for h in (1, 2, 3):
        for r in range(1, 25 if h == 1 else 13):
            e = sorted(elem_divs(block(r, p, h), p)); e = [0]*(r - len(e)) + e
            assert len(e) == r and e[0] == h + val(r, p) and sum(e) == r*r*h
            d = 0
            for k in range(1, r+1):
                d += e[k-1]; vs = val(S(k, r), p)
                assert k*k*h <= d <= k*k*h + vs and ((d == k*k*h) == (vs == 0)), (p, h, r, k, d, vs)
            crit = all(S(k, r) % p for k in range(1, r))
            assert crit == (e == [(2*j-1)*h for j in range(1, r+1)])
            if p >= 2*r - 1: assert crit
            cases += 1; stair += crit
print(f"(b) all parts hold in {cases} (p, h, r) cases; staircase in {stair} of them")
# (c) is the upper bound d_k <= k^2 h + v_p(S_k) attained?
att = tot = 0
for p in (2, 3, 5):
    for r in range(2, 25):
        e = sorted(elem_divs(block(r, p, 1), p)); d = 0
        for k in range(1, r+1):
            d += e[k-1]; tot += 1; att += (d == k*k + val(S(k, r), p))
print(f"(c) upper bound attained in {att}/{tot} (p, r, k) cases with h = 1")
