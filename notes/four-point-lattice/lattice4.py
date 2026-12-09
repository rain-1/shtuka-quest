"""The four-point jet lattice of notebook section 2: local elementary divisors and archimedean minima.

T_r : binary forms of degree 4r-1 over Z  ->  length-r jets at the sections 0, 1, infinity, a/c  (c = a+b).
Run: python3 lattice4.py
"""
import subprocess, sys
from fractions import Fraction as F
from math import comb, gcd, log

def ext_gcd(x, y):
    if y == 0: return (1, 0, x)
    s, t, g = ext_gcd(y, x % y)
    return (t, s - (x//y)*t, g)

def section_jets(point, degree, order):
    x, y = point
    s, t, g = ext_gcd(x, y)
    if g < 0: s, t, g = -s, -t, -g
    assert g == 1 and s*x + t*y == 1
    dx, dy = -t, s
    rows = []
    for j in range(order):
        rows.append([sum(comb(k, i) * x**(k-i) * dx**i * comb(degree-k, j-i) * y**(degree-k-j+i) * dy**(j-i)
                         for i in range(max(0, j-(degree-k)), min(k, j)+1)) for k in range(degree+1)])
    return rows

def evaluation(a, b, r):
    pts = [(0, 1), (1, 1), (1, 0), (a, a+b)]
    return [row for p in pts for row in section_jets(p, 4*r-1, r)]

def val(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v

def elem_divs(M, p):
    """p-adic elementary divisor exponents of an integer matrix (Fraction arithmetic, minimal-valuation pivots)."""
    M = [[F(x) for x in r] for r in M]; n = len(M); out = []
    def v(x):
        return val(x.numerator, p) - val(x.denominator, p)
    for s in range(n):
        best = min(((v(M[i][c]), i, c) for i in range(s, n) for c in range(s, n) if M[i][c] != 0))
        e, i, c = best; out.append(e)
        M[s], M[i] = M[i], M[s]
        for row in M: row[s], row[c] = row[c], row[s]
        for i in range(s+1, n):
            if M[i][s] != 0:
                f = M[i][s]/M[s][s]; M[i] = [x - f*y for x, y in zip(M[i], M[s])]
    return [e for e in out if e]

def lll_norms(M):
    """log Euclidean norms of an LLL-reduced basis of the column lattice, via PARI."""
    n = len(M)
    s = "M=[" + ";".join(",".join(str(x) for x in row) for row in M) + "];B=M*qflll(M);for(j=1,%d,print(log(sqrt(norml2(B[,j])))*1.0))" % n
    out = subprocess.run(["gp", "-q", "-s", "2000000000"], input=s, capture_output=True, text=True).stdout.split()
    return sorted(float(x) for x in out)

if __name__ == "__main__":
    print("1. Local structure: exponents at each bad prime vs (2j-1)h, j = 1..r")
    ok = tot = 0
    for a, b in [(3, 125), (27, 5), (1, 8), (5, 27), (32, 49), (1, 80), (2, 6436341), (112, 2075)][:7 if len(sys.argv) < 2 else 8]:
        c = a + b
        for r in (1, 2, 3, 4):
            M = evaluation(a, b, r)
            for p in sorted({q for q in range(2, 200) if (a*b*c) % q == 0 and all(q % d for d in range(2, q))}):
                h = val(a*b*c, p); e = sorted(elem_divs(M, p)); want = [(2*j-1)*h for j in range(1, r+1)]
                tot += 1; ok += (e == want)
                if e != want: print("   MISMATCH", (a, b, c), r, p, e, want)
    print(f"   {ok}/{tot} (triple, r, p) cases match")
    print("2. Archimedean profile: sorted log-norms of an LLL basis of T_r L_r, divided by r")
    for a, b in [(3, 125), (1, 80), (32, 49), (2, 6436341)]:
        c = a + b
        for r in (2, 4, 6):
            ln = lll_norms(evaluation(a, b, r))
            blocks = [sum(ln[i*r:(i+1)*r])/r/r for i in range(4)]
            print(f"   {a}+{b}={c}, r={r}: block means / r = {[round(x, 2) for x in blocks]};  sorted (0, log a, log b, log c) = {[round(x, 2) for x in sorted([0, log(a), log(b), log(c)])]};  sum/r^2 = {sum(ln)/r/r:.2f} vs log(abc) = {log(a*b*c):.2f}")
