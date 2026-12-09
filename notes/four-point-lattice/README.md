# Two estimates on the four-point jet lattice: what exists and what is missing

**Status.** Exact computation on the lattice of notebook §2 and §21. Sections 1–3 are computed. Section 4 is an argument, not a theorem. Nothing here bounds a height.

## Setting

For coprime a, b and c = a + b, let T_r send binary forms of degree 4r − 1 over ℤ to their length-r jets at the sections 0, 1, ∞, a/c. Notebook §2 shows |det T_r| = (abc)^(r²) and that the cokernel mod p has rank r at every bad prime, so the reduced quotient has order rad(abc)^r.

The open problem from the source audit: find two estimates of one covolume on this object, as in the GRH proof, that relate the cotangent height log c to the reduced collision degree log rad(abc).

## 1. The local side, for all r and p (`block.py`)

At a bad prime p with h = v_p(abc), the p-part of the cokernel is the cokernel of multiplication by u^r on ℤ_p[u]/(u − δ)^r, v_p(δ) = h. In the basis (u − δ)^j this is the triangular matrix with entries C(r, i−j)·δ^(r−(i−j)). The block model agrees with the full 4r × 4r integer matrix in all 18 cases compared.

| Invariant | Value | Checked |
|---|---|---|
| Number of nonzero exponents | r | 84 of 84 (triple, r, p) cases |
| Sum of exponents | r²·h | same |
| Smallest exponent | h + v_p(r) | r ≤ 30, p ≤ 7, h = 1; p = 3, h = 2 |
| Staircase h, 3h, …, (2r−1)h | only for some r | 52 of 84 |

The staircase of notebook §21 is the large-prime case. It holds when 2r − 1 ≤ p. For p ≤ 13 and r ≤ 30 it also holds for some larger r, apparently when 2r ≡ ±1 modulo a power of p, and it never holds at p = 2 for r > 1. Example: 3 + 125 = 128, r = 2, p = 2, h = 7 gives (8, 20), not (7, 21). When p divides r the profile has plateaus: p = 3, r = 9, h = 1 gives (3, 4, 5, 9, 9, 9, 13, 14, 15). The binomial coefficients are the cause, so the correction is governed by base-p carries.

**Two robust numbers.** The total r²h is the full collision degree. The count r is the reduced one. In the language of the GRH proof's local statement (divisibility by p^β on a submodule of controlled index), the saving in index at level β is G(β) = Σ_j min(β, e_j) over the exponents e_j. At β = 1 this is r at every bad prime, for every r and p. So:

> reduced collision degree = the gain at divisibility level β = 1.

## 2. The archimedean side (`lattice4.py`)

LLL-reduced bases of T_r·L_r in the standard norm on jets, for four triples and r = 2, 4, 6:

| Triple | Σ log‖b_i‖ / r² | log(abc) | Block means / r (four blocks of r vectors) |
|---|--:|--:|---|
| 3 + 125 = 128 | 10.95 | 10.78 | 1.11, 3.26, 3.28, 3.30 |
| 1 + 80 = 81 | 8.79 | 8.78 | 0.00, 1.61, 3.23, 3.95 |
| 32 + 49 = 81 | 12.04 | 11.75 | 3.00, 3.01, 3.01, 3.03 |
| 2 + 6436341 = 6436343 | 32.08 | 32.05 | 0.70, 5.82, 11.64, 13.93 |

The basis is nearly orthogonal (the sum exceeds log(abc) by under 3%). There are r vectors of length about min(a,b,c)^r, and the rest of log(abc) is spread over the other 3r. The profile depends on a, b, c through their product and their smallest member. The height log c does not appear as a separate feature.

## 3. Both estimates compute the same number

- Lower bound from divisibility: Σ_p r²·h_p·log p = r²·log(abc).
- Upper bound from short vectors: Σ log‖b_i‖ ≈ r²·log(abc).

So on this lattice the pair of estimates exists and closes up exactly, and it says abc = abc. The reduced degree r·log rad(abc) is the number of nonzero exponents. It has no counterpart among the lengths of short vectors.

Truncating does not help. The sublattice N of forms whose jets vanish mod every bad prime is rad·L_r + (XY(X−Y))^r·ℤ[X,Y]_{r−1}, and (1/rad)·T_r·N has covolume (abc)^(r²)/rad^r. That mixes the two degrees, but both of its estimates are again exact and equal.

## 4. What a successful pair must look like

In the GRH proof the two bounds differ because they are taken on different sides of a chain: divisibility accumulates over m lifts, while the archimedean size of the lifted rows is bounded separately. The difference is m times the prime sum. Here there is one map, so the two sides are one determinant.

A pair on the four-pointed line would need all three of:

1. **A chain.** A sequence of maps out of the same forms, each step adding divisibility at bad primes at level β = 1 only (so the total is counted by rad, not by abc).
2. **An independent archimedean bound** on the chained object in terms of log c, the height of the cotangent line.
3. **A controlled index**, as in the proof's allowed loss, absorbing the small primes p ≤ 2r − 1 where §1 shows the local profile is irregular.

Raising the jet order r is not such a chain: it multiplies the full degree by r² and the reduced degree by r, and both estimates follow it. Hecke correspondences are not one either: the earlier balance identity shows gain and cost agree up to log p/(p+1) per prime.

The one hint §1 gives is that β = 1 is special on this lattice in the same way first powers of inert primes are special in the proof's local term: it is the level at which the count is insensitive to multiplicity.

## 5. A theorem on the collision block

This part is proved. `theorem_check.py` tests every statement (288 cases of (p, h, r) with p ≤ 13).

**Notation.** R is a discrete valuation ring with valuation v and residue characteristic p. Fix δ ∈ R with h = v(δ) ≥ 1 and r ≥ 1. Let A be the matrix of multiplication by u^r on R[u]/(u − δ)^r in the basis 1, (u − δ), …, (u − δ)^(r−1). Its entries are A_ij = C(r, i − j)·δ^(r − i + j) for i ≥ j and 0 otherwise. Let e_1 ≤ … ≤ e_r be its elementary divisor exponents and d_k = e_1 + … + e_k. Put

S_k(r) = ∏_{1 ≤ i, j ≤ k} (r + j − i)/(i + j − 1),

the number of semistandard tableaux of k × k square shape with entries at most r (hook-content formula).

**Theorem 1.**

1. d_r = r²h, and e_1 = h + v(r). In particular all r exponents are positive.
2. For 1 ≤ k ≤ r: k²h ≤ d_k ≤ k²h + v(S_k(r)), and d_k = k²h if and only if p ∤ S_k(r).
3. e_j = (2j − 1)h for all j if and only if p ∤ S_k(r) for every 1 ≤ k ≤ r − 1. This holds whenever p ≥ 2r − 1.

*Proof.* A is lower triangular with diagonal δ^r, so d_r = r²h.

Every k × k minor of A, with rows I and columns J, is homogeneous in δ of degree kr − ΣI + ΣJ with integer coefficient: each term of the determinant picks entries of degrees r − i + σ(i)-th column index, which sum to that number. The degree is smallest for I = {r − k, …, r − 1} and J = {0, …, k − 1}, where it equals k², and every other choice gives degree at least k² + 1. So every minor has valuation at least k²h, which gives d_k ≥ k²h.

The corner minor is δ^(k²)·det[C(r, k − i + j)]_{0 ≤ i, j < k}. Since C(r, m) = e_m(1, …, 1) with r ones, the dual Jacobi–Trudi identity gives det = s_λ(1^r) for the shape λ whose conjugate is (k, …, k), the k × k square. The hook-content formula evaluates it as S_k(r). Hence d_k ≤ k²h + v(S_k(r)).

If p ∤ S_k(r) the corner minor has valuation exactly k²h, so d_k = k²h. If p | S_k(r), the corner has valuation at least k²h + 1 and every other minor at least (k² + 1)h ≥ k²h + 1, so d_k > k²h. This proves part 2.

For e_1: the entries are C(r, m)·δ^(r − m), 0 ≤ m ≤ r − 1. With j = r − m ≥ 1, v(C(r, j)) ≥ v(r) − v(j) and (j − 1)h ≥ j − 1 ≥ v(j), so the valuation is at least h + v(r), with equality at j = 1.

Part 3: the staircase is equivalent to d_k = k²h for all k, hence by part 2 to p ∤ S_k(r) for all k ≤ r; and S_r(r) = 1. If p ≥ 2r − 1 and k ≤ r − 1, every numerator r + j − i lies in [2, 2r − 2], so p divides none of them. ∎

**Theorem 2 (the four-point lattice).** Let a, b be coprime positive integers, c = a + b, and T_r the jet map of the Setting. Then

coker T_r ≅ ⊕_{p | abc} coker A_r(δ_p), with v_p(δ_p) = v_p(abc),

where A_r(δ) is the matrix of Theorem 1 over ℤ_p. Consequently, at each bad prime p with h = v_p(abc):

- the p-part of the cokernel has order p^(r²h), needs exactly r generators, and its smallest invariant is p^(h + v_p(r));
- its invariants are p^h, p^(3h), …, p^((2r−1)h) if and only if p ∤ S_k(r) for 1 ≤ k < r, in particular if p ≥ 2r − 1.

*Proof.* T_r is an isomorphism at good primes (notebook §2). Let p | a; the cases p | b and p | c are the same after moving the collision point to 0 by an integral change of coordinate. Over ℤ_p the sections 1 and ∞ are distinct mod p from each other and from 0 and λ = a/c. The jets at 1 and ∞ are surjective, with kernel ℓ_1^r·ℓ_∞^r·(forms of degree 2r − 1), since each linear form is a unit at the other sections. Multiplication by ℓ_1^r·ℓ_∞^r is invertible on the jet rings at 0 and λ. So the cokernel is that of g ↦ (g mod u^r, g mod (u − δ)^r) on polynomials of degree at most 2r − 1, with u = X/Y and δ = a/c. The first component is surjective with kernel u^r·(polynomials of degree < r), and that kernel maps to the second component by multiplication by u^r on ℤ_p[u]/(u − δ)^r. ∎

**Remarks.**

- The denominators of S_k(r) are the hook lengths of the k × k square. Their product is the squared Fischer norm of det^k from notebook §21 (8,640 for k = 3). The same scalar that normalises the Gram determinants in the GRH proof therefore controls when the collision profile is regular. I do not know whether this is more than a coincidence of both being GL-representation dimensions.
- Part 2's upper bound is not always attained: it is in 889 of 897 cases tested with h = 1, p ≤ 5, r < 25. An exact formula for d_k at small primes is open.
- The reduced collision degree is the number of generators, r·log rad(abc). The theorem shows it is the only invariant of the profile, besides the total, that is independent of p-divisibility of binomial data.
- Nothing here bounds log c.
