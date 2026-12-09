import pickle
from math import log
from ek import val
S = pickle.load(open('S.pkl', 'rb'))
primes = [p for p in range(3, 3000) if all(p % q for q in range(2, int(p**.5)+1))]
inert = [p for p in primes if p % 4 == 3]; split = [p for p in primes if p % 4 == 1]
ent = {k: x for k, x in S.items() if x != 0}
cs = sum(1 for x in ent.values() for p in split if p < 200 and val(x, p) != 0)
ci = sum(1 for x in ent.values() for p in inert if p < 200 and val(x, p) != 0)
print(f"{len(ent)} nonzero entries; nonzero valuations at split p<200: {cs}; at inert p<200: {ci}")
ex = [(k, p, val(x, p)) for k, x in ent.items() for p in split if val(x, p)]
print("all split primes < 3000 with nonzero valuation:", len(ex), ex[:12])
print("\n m   n  weight  log|S|   inert<3000  split<3000   p=2   remaining   largest inert prime dividing")
for (m, n) in [(0, 20), (0, 40), (1, 39), (2, 40), (4, 20), (4, 40), (8, 20), (8, 40)]:
    x = S[(m, n)]
    if x == 0: continue
    tot = log(abs(x.numerator)) - log(x.denominator)
    vi = {p: val(x, p) for p in inert if val(x, p)}
    i = sum(v*log(p) for p, v in vi.items()); s = sum(val(x, p)*log(p) for p in split); t = val(x, 2)*log(2)
    print(f"{m:2d} {n:3d} {4*m+1+2*n:6d} {tot:8.2f} {i:10.2f} {s:10.2f} {t:8.2f} {tot-i-s-t:10.2f}   {max(vi) if vi else '-'}")
# law at inert p: compare with a guess
print("\nfirst n with v_p(S[m][n]) > 0, by m, for inert p:")
for p in (7, 11, 19, 23, 31, 43):
    print(p, [next((n for n in range(0, 41) if (m, n) in ent and val(ent[(m, n)], p) > 0), None) for m in range(9)])
