"""Test v_p(L(a,b)) against the cutoff law at inert primes, and do the product-formula accounting."""
import pickle
from math import log
from ek import val
tab = pickle.load(open('tab.pkl', 'rb'))
B = max(b for _, b in tab)
primes = [p for p in range(3, B + 40) if all(p % q for q in range(2, int(p**.5) + 1))]
inert = [p for p in primes if p % 4 == 3]; split = [p for p in primes if p % 4 == 1]

def pred(a, b, p):
    s, pj = 0, p
    while pj <= b - 1:
        s += (b - 1)//pj; pj *= p*p
    return s - a

# 1. inert primes, three regimes
st = {'above': [0, 0, {}], 'at': [0, 0, {}], 'below': [0, 0, {}]}
for (a, b), x in tab.items():
    for p in inert:
        if p <= a: continue                      # avoid p | a! effects
        v = val(x, p)
        if b > p*a:   key, want = 'above', pred(a, b, p)
        elif b == p*a: key, want = 'at', -1
        else:          key, want = 'below', 0
        st[key][0] += 1; st[key][1] += (v == want)
        d = v - want; st[key][2][d] = st[key][2].get(d, 0) + 1
for k, (n, ok, hist) in st.items():
    print(f"inert, {k:5s} cutoff: {ok}/{n} exact; deviations {dict(sorted(hist.items()))}")
# deviations above the cutoff: where?
dev = {}
for (a, b), x in tab.items():
    for p in inert:
        if p <= a or b <= p*a: continue
        d = val(x, p) - pred(a, b, p)
        if d:
            c = 'b-pa = p+1' if b - p*a == p + 1 else ('(p^2-1) | (b-pa)... ' if (b - p*a) % (p*p - 1) == 0 else ('(p^2-1) | (a+b)' if (a + b) % (p*p - 1) == 0 else ('p > b' if p > b else 'other')))
            dev.setdefault((c, d > 0), []).append((a, b, p, d))
for k, v in sorted(dev.items()): print("  ", k, len(v), v[:6])
# 2. split primes
n = z = 0
for (a, b), x in tab.items():
    for p in split:
        if p <= b: n += 1; z += (val(x, p) == 0)
print(f"split p <= b: v_p = 0 in {z}/{n}")
# 3. product formula: log|L| = small-prime part + cofactor
print("\n  a    b   log|L|   inert p<=b   split p<=b   p=2    cofactor (p>b)   cutoff sum  sum_{inert p<=b/a}(b/p-a)log p")
for a, b in [(0, 80), (0, 160), (1, 79), (1, 159), (2, 158), (4, 156), (8, 160), (16, 160), (24, 160)]:
    x = tab[(a, b)]
    tot = log(abs(x.numerator)) - log(x.denominator)
    i = sum(val(x, p)*log(p) for p in inert if p <= b)
    s = sum(val(x, p)*log(p) for p in split if p <= b)
    t = val(x, 2)*log(2)
    ideal = sum(max(b/p - a, 0)*log(p) for p in inert)
    print(f"{a:3d} {b:4d} {tot:9.2f} {i:10.2f} {s:12.2f} {t:7.2f} {tot-i-s-t:12.2f} {ideal:18.2f}")
