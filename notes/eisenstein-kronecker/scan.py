import pickle, sys
from ek import L, val
from fractions import Fraction as F
B = int(sys.argv[1]) if len(sys.argv) > 1 else 160
A = int(sys.argv[2]) if len(sys.argv) > 2 else 24
tab = {}
for a in range(0, A+1):
    for b in range(a+4, B+1):
        if (a+b) % 4: continue
        tab[(a, b)] = L(a, b)
pickle.dump(tab, open('tab.pkl', 'wb'))
for p in (3, 7, 11, 5, 13):
    print(f"--- p={p}: rows a, columns b (b = a+4, a+8, ...): v_p(L(a,b))")
    for a in range(0, min(A, 13)+1):
        row = [val(tab[(a, b)], p) for b in range(a+4, B+1, 4)]
        print(f"a={a:2d}:", ' '.join('.' if v is None else f"{v:2d}" for v in row[:34]))
