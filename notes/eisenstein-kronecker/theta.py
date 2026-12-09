"""Jets at tau = i of the CM theta series  theta_m = sum_{l in Z[i]} l^(4m) e^(pi i tau |l|^2)   (weight 4m+1).

Exact arithmetic in Q[P, A, B] * T with T = theta3^2, A = theta2^4, B = theta4^4, P = E2:
  D T = T (P + A - B)/12,  D A = A (P + A + 2B)/6,  D B = B (P - 2A - B)/6,  D P = (P^2 - A^2 - AB - B^2)/12.
At tau = i: P* = 0, A = B = 1/2 in units theta3(i)^4 = 1.
S[m][n] = (Maass-Shimura)^n theta_m (i).  By Rodriguez-Villegas--Zagier these are square roots of central Hecke L-values.
"""
import sys, pickle
from fractions import Fraction as F
from ek import val

def D(u):
    w = {}
    def add(key, x):
        y = w.get(key, 0) + x
        if y: w[key] = y
        else: w.pop(key, None)
    for (i, j, k), x in u.items():       # monomial P^i A^j B^k, implicit factor T
        # from T
        add((i+1, j, k), x/12); add((i, j+1, k), x/12); add((i, j, k+1), -x/12)
        if i:
            add((i+1, j, k), x*i/12); add((i-1, j+2, k), -x*i/12); add((i-1, j+1, k+1), -x*i/12); add((i-1, j, k+2), -x*i/12)
        if j:
            add((i+1, j, k), x*j/6); add((i, j+1, k), x*j/6); add((i, j, k+1), x*j/3)
        if k:
            add((i+1, j, k), x*k/6); add((i, j+1, k), -x*k/3); add((i, j, k+1), -x*k/6)
    return w

# ---- q-series in the nome q = e^(pi i tau)
def series(m, prec):
    """theta_m, theta3^2, A, B, P as integer coefficient lists mod q^prec."""
    def mul(u, v):
        w = [0]*prec
        for i, x in enumerate(u):
            if x:
                for j, y in enumerate(v[:prec-i]):
                    if y: w[i+j] += x*y
        return w
    r = int(prec**.5) + 2
    th3 = [0]*prec; th4 = [0]*prec
    for n in range(-r, r+1):
        if n*n < prec: th3[n*n] += 1; th4[n*n] += (-1)**abs(n)
    T = mul(th3, th3); B = mul(mul(th4, th4), mul(th4, th4)); A = [x - y for x, y in zip(mul(T, T), B)]
    P = [0]*prec; P[0] = 1                        # E2(tau) in nome q: 1 - 24 sum sigma(n) q^(2n)
    for n in range(1, prec):
        if 2*n < prec: P[2*n] = -24*sum(dd for dd in range(1, n+1) if n % dd == 0)
    th = [0]*prec
    for a in range(-r, r+1):
        for b in range(-r, r+1):
            if a*a + b*b < prec:
                z = complex(a, b); 
                # exact Gaussian integer power
                x, y = 1, 0
                for _ in range(4*m): x, y = x*a - y*b, x*b + y*a
                th[a*a + b*b] += x
    return th, T, A, B, P, mul

def express(m):
    """theta_m = T * sum_i c_i A^i B^(2m-i): solve for c_i."""
    prec = 2*m + 6
    th, T, A, B, P, mul = series(m, prec)
    cols = []
    for i in range(2*m + 1):
        s = T[:]
        for _ in range(i): s = mul(s, A)
        for _ in range(2*m - i): s = mul(s, B)
        cols.append(s)
    n = 2*m + 1
    M = [[F(cols[c][r]) for c in range(n)] + [F(th[r])] for r in range(prec)]
    piv = []; row = 0
    for c in range(n):
        p = next((r for r in range(row, prec) if M[r][c] != 0), None)
        assert p is not None
        M[row], M[p] = M[p], M[row]
        M[row] = [x/M[row][c] for x in M[row]]
        for r in range(prec):
            if r != row and M[r][c] != 0:
                f = M[r][c]; M[r] = [x - f*y for x, y in zip(M[r], M[row])]
        row += 1
    assert all(M[r][n] == 0 for r in range(row, prec)), "theta_m not in the span"
    return {(0, i, 2*m - i): M[i][n] for i in range(n) if M[i][n] != 0}

def at_i(u):
    return sum(x * F(1, 2)**(j + k) for (i, j, k), x in u.items() if i == 0)

if __name__ == "__main__":
    Mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    Nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    # check the derivation against q-series for m = 1
    th, T, A, B, P, mul = series(1, 40)
    g = express(1); dg = D(g)
    def ev(u):
        s = [0]*40
        for (i, j, k), x in u.items():
            t = T[:]
            for _ in range(i): t = mul(t, P)
            for _ in range(j): t = mul(t, A)
            for _ in range(k): t = mul(t, B)
            s = [a + x*b for a, b in zip(s, t)]
        return s
    assert ev(g) == th and ev(dg) == [F(n, 2)*c for n, c in enumerate(th)], "derivation check failed"
    print("derivation check passed (m = 1, 40 terms)", file=sys.stderr)
    S = {}
    for m in range(0, Mmax + 1):
        u = express(m) if m else {(0, 0, 0): F(1)}
        for n in range(Nmax + 1):
            S[(m, n)] = at_i(u)
            u = D(u)
        print("m", m, "done", file=sys.stderr)
    pickle.dump(S, open('S.pkl', 'wb'))
    for p in (3, 7, 11, 19, 5, 13):
        print(f"--- p={p}: v_p(S[m][n]), rows m (weight 4m+1), columns n = 0..{min(Nmax,40)}  ('.' = zero)")
        for m in range(Mmax + 1):
            print(f"m={m:2d}:", ' '.join('.' if S[(m, n)] == 0 else f"{val(S[(m, n)], p):2d}" for n in range(min(Nmax, 40) + 1)))
