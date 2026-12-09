"""Local collision block: multiplication by u^r on Z_p[u]/(u-delta)^r, v_p(delta) = h.
Matrix in the basis (u-delta)^j: entries C(r, i-j) delta^(r-(i-j)).  Elementary divisor exponents."""
from math import comb
from lattice4 import elem_divs, evaluation, val
def block(r, p, h):
    d = p**h
    return [[comb(r, i-j) * d**(r-(i-j)) if i >= j else 0 for j in range(r)] for i in range(r)]
if __name__ == "__main__":
    # agreement with the full lattice
    for (a, b), p in [((3, 125), 2), ((3, 125), 3), ((3, 125), 5), ((27, 5), 5), ((1, 80), 2), ((1, 80), 3)]:
        h = val(a*b*(a+b), p)
        for r in (2, 3, 4):
            assert sorted(elem_divs(evaluation(a, b, r), p)) == sorted(elem_divs(block(r, p, h), p)), (a, b, p, r)
    print("block model agrees with the full 4r x 4r lattice in 18 cases")
    print("law (2j-1)h holds exactly when: ")
    for p in (2, 3, 5, 7, 11, 13):
        good = [r for r in range(1, 31) if sorted(elem_divs(block(r, p, 1), p)) == [2*j-1 for j in range(1, r+1)]]
        print(f"  p={p}: r in {good}")
    print("profiles for h=1 (sum is always r^2):")
    for p, r in [(2, 8), (2, 16), (3, 9), (3, 27), (5, 25), (5, 10), (5, 12), (7, 14)]:
        e = sorted(elem_divs(block(r, p, 1), p))
        print(f"  p={p} r={r}: {e}")
    print("smallest exponent (divisibility of the whole block) for h=1, r=1..30:")
    for p in (2, 3, 5, 7):
        print(f"  p={p}:", [min(elem_divs(block(r, p, 1), p)) for r in range(1, 31)])
    print("  h=2, p=3:", [min(elem_divs(block(r, 3, 2), 3)) for r in range(1, 31)])
