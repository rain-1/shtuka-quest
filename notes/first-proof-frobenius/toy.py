"""Rank-one toy for the circle of legs: weights on (Z/N)^x, primes acting by multiplication.

Run: python3 toy.py
1. Local: number of cyclic base-p carries in k+l (= valuation of a Jacobi sum by Stickelberger)
   equals the weight sum over the Frobenius orbit, sum_i floor({a p^i/N}+{b p^i/N}).
2. Global: Q = prod_{m<=X} m^{w(m mod N)}.  v_p(Q) = sum_j sum_b w(p^j b) #{m<=X/p^j, m=b mod N}:
   the prime reads the weight at the leg it moves b to.
3. What the product formula for Q gives about primes in residue classes.
"""
from fractions import Fraction
from math import log, sqrt, gcd

def digit_sum(k, p):
    s = 0
    while k:
        s += k % p; k //= p
    return s

def carries(k, l, p, q):
    """Carries in k + l taken modulo q - 1 (cyclic base-p addition)."""
    return (digit_sum(k, p) + digit_sum(l, p) - digit_sum((k + l) % (q - 1), p)) // (p - 1)

checked = 0
for N in (5, 7, 8, 9, 11, 12, 13, 16, 20):
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if gcd(p, N) != 1: continue
        f = 1
        while pow(p, f, N) != 1: f += 1
        q = p**f
        for a in range(1, N):
            for b in range(1, N):
                if (a + b) % N == 0: continue
                k, l = a*(q-1)//N, b*(q-1)//N
                orbit = sum((Fraction(a*p**i % N, N) + Fraction(b*p**i % N, N)) >= 1 for i in range(f))
                assert carries(k, l, p, q) == orbit
                checked += 1
print(f"1. Stickelberger as an orbit sum: {checked} (N, p, a, b) cases agree exactly.")

def sieve(X):
    spf = list(range(X+1))
    for i in range(2, int(X**.5)+1):
        if spf[i] == i:
            for j in range(i*i, X+1, i):
                if spf[j] == j: spf[j] = i
    return spf

X = 300000
spf = sieve(X)
weights = {
    "N=5, real character": (5, {1: 1, 2: -1, 3: -1, 4: 1}),
    "N=7, leg 1 minus leg 3": (7, {1: 1, 2: 0, 3: -1, 4: 0, 5: 0, 6: 0}),
    "N=12, character with kernel {1,5}": (12, {1: 1, 5: 1, 7: -1, 11: -1}),
}
for name, (N, w) in weights.items():
    val = {}
    logQ = 0.0
    for m in range(2, X+1):
        wm = w.get(m % N, 0)
        if not wm: continue
        logQ += wm*log(m)
        t = m
        while t > 1:
            p = spf[t]; val[p] = val.get(p, 0) + wm; t //= p
    bad = 0
    for p in list(val) + [101, 1009]:
        if N % p == 0: continue
        pred, pj = 0, p
        while pj <= X:
            y = X // pj
            pred += sum(w.get(pj*b % N, 0) * ((y - b)//N + 1) for b in range(1, N+1) if y >= b)
            pj *= p
        bad += pred != val.get(p, 0)
    assert bad == 0
    # product formula: log|Q| = sum_p v_p log p ; compare sizes
    primes = [p for p in range(2, X+1) if spf[p] == p and N % p]
    psi_w = sum(w.get(p % N, 0)*log(p) for p in primes)      # theta(X; w), prime powers omitted
    total = sum(v*log(p) for p, v in val.items())
    assert abs(total - logQ) < 1e-6
    big = sum(abs(v)*log(p) for p, v in val.items())
    print(f"2-3. {name}: valuations match the moved-leg formula at every prime.")
    print(f"     log|Q| = {logQ:9.3f}   (log X = {log(X):.2f});  sum |v_p| log p = {big:11.1f}")
    print(f"     theta(X; w) = {psi_w:9.2f},  /sqrt(X) = {psi_w/sqrt(X):6.3f}")
    # the identity as a relation among theta(X/k; w): coefficients are partial sums of w
    S = [0]
    for k in range(1, 4*N+1): S.append(S[-1] + w.get(k % N, 0))
    print(f"     coefficients S(k) of theta(X/k) - theta(X/(k+1)), k=1..{2*N}: {S[1:2*N+1]}")
