"""Fermat IsDisc witnesses at the primes dividing N and at infinity.

Run with python3 fermat_discs.py (SymPy and mpmath). Rational arithmetic
certifies the leading terms, cancellation on the other sheets, and tails.
The output gives conservative enclosures, not optimized archimedean radii.
"""
from fractions import Fraction as Q
from math import comb, log
import sympy as sp
import mpmath as mp

TRIPLES = [(1, 8, 9), (3, 125, 128), (1, 242, 243), (2, 6436341, 6436343)]


def valuation(x, p):
    if not x:
        raise ValueError("zero has infinite valuation")
    def order(n):
        n = abs(n)
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        return k
    return order(x.numerator) - order(x.denominator)


def power_series(poly, alpha, length):
    """Truncate poly**alpha using poly * F' = alpha * poly' * F."""
    coeff = [Q(1)]
    for k in range(1, length):
        coeff.append(sum((i*(alpha+1)-k)*poly[i]*coeff[k-i]
                         for i in range(1, min(k, len(poly)-1)+1))/k)
    return coeff


def convolution_at(a, b, k):
    return sum(a[i]*b[k-i] for i in range(max(0, k+1-len(b)), min(len(a), k+1)))


def witnesses(n, ratio, length):
    poly = [Q(1)] + [-ratio*comb(n,i) for i in range(1,n+1)]
    plus = [power_series(poly,Q(j,n),length) for j in range(n)]
    minus = [power_series(poly,-Q(j,n),length) for j in range(n)]
    genus = (n-1)*(n-2)//2
    for k in range(2*genus, 4*genus+1):
        rows = [[s[d-i] if i<=d else 0 for i in range(k)]
                for j,s in enumerate(minus) for d in range(k-j+1,k)]
        # Choose the high coefficients as pivots first. This keeps the low
        # jets of B close to the constant polynomial whenever possible.
        eq = sp.Matrix([list(reversed(row[1:]))+[-row[0]] for row in rows])
        reduced, pivots = eq.rref()
        assert k-1 not in pivots
        B = [Q(1)] + [Q(0)]*(k-1)
        for row, col in enumerate(pivots):
            B[k-1-col] = Q(reduced[row,-1])
        A = [[convolution_at(B,s,d) for d in range(k)] for s in minus]
        assert all(all(not z for z in a[k-j+1:]) for j,a in enumerate(A))
        coeff = [sum(convolution_at(a,s,d) for a,s in zip(A,plus))/n for d in range(length)]
        # On the other sheets the Fourier sum of the common k-jet B vanishes.
        for a,s in zip(A,plus):
            assert all(convolution_at(a,s,d)==B[d] for d in range(k))
        assert coeff[0]==1
        yield A, coeff


def data(n,a,b,c):
    p = 2 if n==4 else 5
    ratio = Q(a,b)
    genus = (n-1)*(n-2)//2
    length = 4*genus + 16
    r = Q(1)
    while ratio*((1+2*r)**n-1)<=Q(1,2):
        r *= 2
    while ratio*((1+r)**n-1)>Q(1,2):
        r /= 2
    # On the closed wild disk the binomial series is integral once
    # each coefficient of U is divisible by p**(v_p(n)+ceil(1/(p-1))).
    vp_n = valuation(Q(n),p)
    exponent = min((valuation(ratio*comb(n,i),p)-vp_n-Q(1,p-1))/i for i in range(1,n+1))
    r_arch = r
    wild_power = Q(exponent)
    for polys, coeff in witnesses(n,ratio,length):
        arch_bound = 2*sum(abs(v)*r**i for poly in polys for i,v in enumerate(poly))/n
        wild_bound = max(vp_n-valuation(v,p)+i*exponent for poly in polys for i,v in enumerate(poly) if v)
        # For d>=length, |coeff_d| <= M / r**d, so one root test
        # at length controls the whole tail. Use exact dyadic dilation.
        def passes(s):
            return arch_bound*(s/r)**length<=1 and all(abs(v)*s**d<=1 for d,v in enumerate(coeff))
        if not passes(r_arch):
            low, high = Q(0), r_arch
            for _ in range(12):
                mid = (low+high)/2
                if passes(mid):
                    low=mid
                else:
                    high=mid
            r_arch=low
        wild_power = min(wild_power,Q(exponent)-Q(max(0,wild_bound),length),
                         *(Q(valuation(v,p),d) for d,v in enumerate(coeff) if d and v))
    # xi=x/x0-1, dt/dxi=x0/(N*y0**(N-1)) at P.
    frame_arch = (a/c)**(1/n)/(n*(b/c)**(1-1/n))
    frame_wild = vp_n + ( (n-1)*valuation(Q(b,c),p)-valuation(Q(a,c),p) )/Q(n)
    arch_lo = frame_arch*float(r_arch)
    theta=mp.mpf(1)/n
    A=(1-theta)/2
    B=(1-3*theta)/2
    gamma=mp.gamma
    constant=gamma(1-theta)/gamma(1+theta)*mp.sqrt(
        gamma(1-A)*gamma(1-B)*gamma(A+theta)*gamma(B+theta)/
        (gamma(1-theta-A)*gamma(1-theta-B)*gamma(A)*gamma(B)))
    # A uniform Schwarz-Pick upper bound using lambda<=1/2.
    arch_hi=float((1-mp.mpf(a)/c)**(-2*A)/(n*constant))
    wild_lo = wild_power + frame_wild
    wild_hi = Q(3) if n==4 else Q(11,8)
    # Exchange X and Z when the section approaches infinity. The pullback
    # of the new differential is a unit times x**(n-3) * eta.
    wild_hi -= Q(n-3,n)*valuation(Q(c),p)
    away = (1-3/n)*(log(c)-valuation(Q(c),p)*log(p))
    h_lo = away-float(wild_hi)*log(p)-log(arch_hi)
    h_hi = away-float(wild_lo)*log(p)-log(arch_lo)
    assert arch_lo<=arch_hi and wild_lo<=wild_hi and h_lo<=h_hi
    return n, c, away, str(wild_lo), str(wild_hi), arch_lo, arch_hi, h_lo, h_hi, (1-3/n)*log(c)


if __name__=="__main__":
    print("N c good_height wild_lower_power wild_upper_power arch_lower arch_upper h_lower h_upper projective")
    for N in (4,5):
        for triple in TRIPLES:
            print(*data(N,*triple),flush=True)
