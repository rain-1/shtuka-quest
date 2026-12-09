# One global isogeny construction for 1 + 8 = 9

**Abstract.** We specialize the classical cyclic-isogeny correspondence of level 1265 to the marked elliptic curve associated with the triple 1 + 8 = 9. Point counts at five auxiliary primes certify that the fibre is a single closed point of degree 1728. At suitable places over 5, 11 and 23, the corresponding prime-degree factors reduce to relative Frobenius. Division-polynomial calculations recover the marked quotient parameters and verify convergence to independently identified canonical lifts through the fourth p-adic digit. The result describes a finite-level candidate for the local maps sought in the absolute-shtuka question. A global Frobenius pullback remains to be constructed.

## The object over the rational numbers

Scale the Legendre coordinates by X = 9x, Y = 27y. The resulting marked curve is E given by Y² = X(X−9)(X−1), with roots ordered as 0, 9, 1. Their ratio is λ = 1/9. This model is smooth over R = Z[1/6]. Fix N = 1265 = 5·11·23. Multiplication by N gives a single finite flat group scheme E[N] over R.

Let S over Q parametrize cyclic subgroups H of order N in E[N]. A geometric point is exactly a choice of one line in each of the two-dimensional spaces E[p] for p = 5, 11, 23. Thus S has degree (5+1)(11+1)(23+1) = 1728. Over S there is a tautological H and a single universal isogeny f from E to E/H. For each divisor d of N its intermediate quotient is E/H[d]. Quotient by any two of the three factors in either order gives the same quotient by their sum. All steps carry the ordered two-torsion along the maps.

This description gives equations for the base field without expanding a large polynomial. Write j₀ = 1556068/81. Then S is the spectrum of the tensor product, over Q, of Q[Yₚ]/Φₚ(j₀,Yₚ) for p = 5,11,23, where Φₚ is the classical modular polynomial. Because E has rational nonintegral j, it has no complex multiplication. Distinct kernels of the same degree have distinct geometric target j-values: if two targets were isomorphic, both maps would lie in the same rank-one Hom group, and equality of degrees forces the maps to agree up to sign. The certificate below proves that this tensor product is a field, denoted L. In particular f can also be viewed as one isogeny over a number field of degree 1728.

Over O_L[1/6], take the schematic closure of the kernel inside E[N]. It is finite flat (over a Dedekind base the closure is torsion-free), and the quotient extends to an elliptic scheme. Pullback gives one map of rank-two de Rham bundles, f* from H¹_dR(E/H) to H¹_dR(E). Its determinant is N under the cup-product degree normalization, so it is invertible away from primes over 5, 11, 23. At such primes one must still select the branch described below.

## Why the branch is Frobenius

At each of the three p the reduction is ordinary. The elliptic curve over Z_p has a canonical subgroup of order p, the multiplicative part of its p-divisible group at level one. Its nonzero geometric generic points reduce to the identity. Its special fibre is ker(F), where F is relative Frobenius. The quotient by it therefore reduces to relative Frobenius, with its natural target identification. For a curve over F_p that target is E itself.

One can use the Q-defined correspondence S with this local rule without choosing a number field embedding. To interpret the same construction on the single field L, choose a place over p for which H[p] is canonical. Such places exist: after embedding the geometric torsion into an algebraic closure of Q_p, choose the canonical line in E[p] and any lines in the other two factors. This gives a geometric point of S, hence an embedding of L. The intermediate quotient by H[p] then has the claimed special fibre. The whole degree-1265 map also has the prime-to-p factors; Frobenius is the particular degree-p factor. The other two lines and the resulting place need not be unique.

In characteristic zero E itself has no degree-p endomorphism. The target above is allowed to move. Iterated canonical quotients converge to the canonical lift of the special fibre. In compatible Serre–Tate coordinates over an unramified extension, each step sends q to q^p; the split, canonical parameter is q=1. Starting from q≡1 mod p, each step gains at least one digit. At the limiting deformation the quotient is a self-isogeny lifting Frobenius, fixed by its specified reduction. For p=5 its quadratic algebra is Q(i); for 11 and 23 it is Q(√−7). These are endomorphism algebras of different local limiting curves. If desired, the iterated paths belong to the global tower of cyclic subgroups of order N^n, with the order-p^n component giving the corresponding p-path; no connectedness claim in higher level is needed.

## A calculation from the global torsion equations

For odd p the roots of the p-division polynomial are the abscissae X_Q, one per pair {Q,−Q}. Reverse this polynomial, normalize to be monic and call the new variable T=1/X. For the connected kernel the reciprocal roots reduce to zero. Modulo p its factor is T^((p−1)/2), coprime to the other factor because the reduction is ordinary. Hensel lift this factor to the requested precision. Reversing the monic factor gives D(z) = ∏(1−z/X_Q) over the connected kernel, one representative per sign pair.

The ratio of the quotient curve's marked roots is

    λ_out = (1/9)^p [D(9)/D(1)]^4.

One way to see the formula is to use normalized Legendre coordinates u=X/9. The quotient x-map with the mark at zero translated to zero has the same divisor as u times ∏[(u−λ/u_Q)/(u−u_Q)]². The zeros come from translating the kernel by the two-torsion point at zero, and the poles come from the kernel. The remaining common scale cancels on taking its values at λ and 1 in ratio. This gives the expression above. In later steps with roots 0,1,v, the expression is v^p [D(1)/D(v)]^4. It works to higher precision than the first-order scan.

| p | 1/9 mod p² | quotient mod p² | quotient mod p³ | Frobenius trace |
|---:|---:|---:|---:|---:|
| 5 | 14 | 24 | 49 | −2 |
| 11 | 27 | 71 | 1160 | 4 |
| 23 | 294 | 432 | 961 | −8 |

The first quotient in general agrees with the canonical lift only through p². For example, at 5 the first answer mod 125 is 49, whereas the canonical answer −1 is 124. Repeating the very same quotient resolves the difference.

| p | original λ mod p⁴ | quotient 1 | quotient 2 | quotient 3 | independent canonical λ mod p⁴ |
|---:|---:|---:|---:|---:|---:|
| 5 | 139 | 49 | 374 | 624 | 624 |
| 11 | 8134 | 10477 | 1523 | 8178 | 8178 |
| 23 | 62187 | 232134 | 53861 | 90362 | 90362 |

A fourth iteration fixes the displayed result in all three rows. The rightmost column comes independently from the Gaussian marked parameter −1 at 5 and the discriminant −7 CM equation j(λ) = −3375 at 11 and 23. At 11 the relevant factor is 16λ²−λ+1. At 23 it is λ²−λ+16. Each has a unique simple Hensel root over its given residue. The torsion computation uses neither equation as input.

## Finite certificate for the field degree

For an auxiliary good prime r distinct from the levels, count E(F_r) to get t = r+1−#E(F_r). Frobenius on each E[p] has characteristic polynomial Z²−tZ+r. When the roots are distinct mod p, the projective order is the first n for which Z^n is scalar in the quadratic algebra defined by that polynomial. When the discriminant is divisible exactly once by p, Frobenius mod p is a nonscalar Jordan block and has projective order p. Indeed a scalar reduction of an integral two-by-two matrix forces the discriminant to be 0 mod p².

| factor isolated | r | t | projective orders at 5, 11, 23 | power |
|---:|---:|---:|---|---:|
| 5 | 19 | −4 | 5, 4, 22 | 44 |
| 11 | 59 | 4 | 5, 11, 6 | 30 |
| 23 | 167 | 24 | 6, 4, 23 | 12 |

Raising each Frobenius to the indicated power gives a p-cycle in the indicated factor and identity on the others. The p-cycle on P¹(F_p) fixes a unique line. For each p there is also a Frobenius with irreducible characteristic polynomial mod p: r=7, t=0 for p=5, and r=13, t=−2 for p=11 and 23. Conjugate the isolated p-cycle by this group element. Its unique fixed line changes, and the conjugate is still supported only in that factor. Together the two cycles act transitively on the p+1 lines, since the second moves the first cycle's fixed point into its other orbit. Independent transitivity in each factor implies transitivity on the whole product. This proves S is connected. In particular it has no rational point and a single cyclic kernel realizing this construction cannot be chosen over Q. The correspondence itself is defined over Q.

## Scope and reproduction

The three-prime input and local rule provide a global correspondence, a global isogeny over its field of definition, and a cohomological modification. They do not identify the target de Rham bundle as the pullback of the source by one absolute Frobenius on a global base. The prescription also works for other ordinary elliptic curves and supplies no height inequality or special role for high-quality abc triples. Those are further requirements if the proposal is meant to identify the conjectural absolute shtuka.

Run `python check.py` with Python 3.9+ and SymPy. It regenerates the orbit certificate, reciprocal kernel polynomials, quotient residues, and iteration checks.

References:

- Andrew Sutherland, [Classical modular polynomials](https://www-math.mit.edu/~drew/ClassicalModPolys.html).
- Katz and Mazur, [Arithmetic Moduli of Elliptic Curves](https://math.bu.edu/people/jsweinst/AWS/Files/KatzMazurArithmeticModuli.pdf).
- Borger and Gurney, [Canonical lifts of families of elliptic curves](https://maths-people.anu.edu.au/~borger/papers/_all/CanonicalLiftsOfFamiliesOfEllipticCurves.pdf).
- [Lubin–Serre–Tate canonical lift and convergence](https://www.lix.polytechnique.fr/Labo/Francois.Morain/Crypto/IsogenyParty/lercier.pdf).
