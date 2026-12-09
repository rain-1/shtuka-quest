# Where Frobenius acts in the first GRH proof

**Status.** Sections 1–3 trace the local structures in the compact Lean edition. Section 4 proposes an interpretation of the unreleased object. The source audit in §8 follows the actual lattice declarations and selected proof steps. The numerical checks use exact arithmetic. This reading has not been checked by rebuilding Lean.

## 1. How unramified primes act on the infinite places

The proof works over E = K(ζ), K = ℚ(√−d), ζ of order N₁ ([Data/Different](../../grh-compact/src/New/Data/Different.lean), [Data/WeilDataOfE](../../grh-compact/src/New/Data/WeilDataOfE.lean)).

- The set Φ of infinite places of E is a group, identified with Gal(E/K) and with (ℤ/N₁)^× (`placeMulEquiv`): the place named a is ζ ↦ ζ^a.
- The Frobenius element at a prime p ∤ N₁d is the place named (p/d)·p, with sign (p/d) for conjugation (`frobElem`). These permutations commute.
- The prime sum uses the real weight `nominalWeight`, equal to a/x at the thick places and a/x₁ elsewhere. The algebraic form has a separate, rounded stage weight `Data.w`.
- The quantity that becomes the prime-number error term is
  `primeSum(y, σ) = Σ_{ν ≤ a} Λ(ν)(1 − (ν/d))·max(y/ν − w(−ν·σ), 0)`
  The von Mangoldt factor Λ selects prime powers. At ν = pᵉ the weight is read at −pᵉσ. An inert prime contributes through odd exponents, the ramified prime d through every positive exponent, and a split prime contributes zero. [Data/AdmissibleData](../../grh-compact/src/New/Data/AdmissibleData.lean)

So the arithmetic of primes in residue classes is encoded as: a weight function on a finite set of legs, and each prime acting on the legs by a permutation.

## 2. The same structure appears three times

| Where | Object | How Frobenius enters |
|---|---|---|
| [TwistedHecke/TwistingData](../../grh-compact/src/New/TwistedHecke/TwistingData.lean), [Columns/TwistedHeckeType](../../grh-compact/src/New/Columns/TwistedHeckeType.lean) | The weight of algebraic forms at an inert p: a tensor product over a circle of letters s ∈ ℤ/N of symmetric powers of the standard representation read through ι_s, alternately dualised | ι_{s+1} ≡ ι_s^P mod p. The letters are the "tops linked in a circle by Frobenius and conjugation". Mod p this is a Steinberg tensor product of Frobenius twists |
| [Curve/JetDivisibility](../../grh-compact/src/New/Curve/JetDivisibility.lean), [Curve/FormalParameter](../../grh-compact/src/New/Curve/FormalParameter.lean) | Jets (honest derivatives) of CM theta functions at non-split p | "The partners of a place σ are the −p^e σ." Couplings Σ Z_σ^{p^j}·Z_{partner} take back what derivatives gain, leaving about (a/p − w)₊: "this is the weight of the prime sum" |
| [Lift/ExponentLattices](../../grh-compact/src/New/Lift/ExponentLattices.lean), [Lift/LongGap](../../grh-compact/src/New/Lift/LongGap.lean) | Breuil–Kisin modules of crystalline lattices over S ⊂ A_inf | Exponents are prescribed "at each φ^a(E)", indexed by letters (units of 𝔽_{p^f}); cup products are killed by "a walk along Frobenius orbits" |

Two further pieces use the same index set:

- **Heights.** A height is defined for families indexed by pairs (ℓ, ι : ℂ ≅ ℚ̄_ℓ), and the product formula is stated for such families ([Heights/Heights](../../grh-compact/src/New/Heights/Heights.lean), `PrimePadicIso`). Each ι turns infinite places into ℓ-adic embeddings, so a "place" of the argument is a pair (finite prime, way of reading the legs at it).
- **Stepanov.** `stepanov_count` and `root_lemma` ([TwistedHecke/RootLemma](../../grh-compact/src/New/TwistedHecke/RootLemma.lean)) bound exponents of polynomials in a circle of variable sets related by Frobenius: zeros at all q residue points against degree. This is Stepanov's count applied to the circle of legs, not to points of a curve.

## 3. What this says in shtuka language

- A Breuil–Kisin module is a module M over S with an isomorphism φ*M ≅ M away from E = 0. It has a local shtuka interpretation with one leg. The exponents along the divisors φ^a(E), indexed by cyclically permuted letters, suggest a possible interpretation in terms of several legs. The files cited here explicitly supply the divisors and lattice conditions.
- The twisting data are the representation-theoretic shadow of the same thing: one algebraic weight per leg, legs cyclically permuted by Frobenius, closing up after N steps.
- The derivative that produces the prime sum is an ordinary derivative of a theta function at a CM point. Its p-adic size is controlled by Frobenius on the legs. No arithmetic derivative of a number appears.

The Breuil–Kisin modules give a local shtuka interpretation at a fixed prime. The product formula combines numerical estimates across primes. Constructing a global module would require transition or descent data beyond this numerical identity.

## 4. A guess at the shape of the absolute object

What the first proof constructs prime by prime, a native object would carry all at once:

- **Base.** One candidate would have commuting Frobenius lifts ψ_p. On a fixed cyclotomic ring ℤ[ζ_N], ζ_N ↦ ζ_Nᵖ defines an automorphism for p ∤ N. At p | N the proposed image has smaller order. Already on ℤ[i] the assignment i ↦ −1 at p = 2 violates i² + 1 = 0. A polynomial variable q does admit all the substitutions q ↦ qᵖ before specializing.
- **Legs.** The infinite places, with a weight at each.
- **Structure.** A module M with isomorphisms ψ_p*M ≅ M away from the legs, for every p, commuting with each other, with poles bounded by the weights.

Letting N₁ grow (the proof takes about x¹¹ tops) points at a base like ℤ[q] with ψ_p : q ↦ q^p and legs at cyclotomic polynomials, which is the setting of Scholze's q-de Rham and Habiro-ring work. That would fit Alpöge's remark that Scholze and collaborators were there first. I have no evidence beyond this fit.

## 5. Links to our own experiments

- **CM points.** At a good ordinary prime away from the CM-order conductor, a lift with the full local CM action is the canonical lift. The census asks only for agreement to first order at an individual prime.
- **Three-prime note.** The correspondences at 5, 11 and 23 on the tested non-CM curve failed the proposed global Frobenius comparison. The abelian permutation action in the compact proof is defined on the labels of embeddings. Lifting it to maps on a global family is a separate problem.
- **Rank one.** For Hecke characters the statement "valuation at p = sum of weights over the legs inducing p" is the Shimura–Taniyama formula (Stickelberger for Jacobi sums). The prime sum is its higher-rank, jet-level version.

## 6. What this does not explain

- **Non-abelian fields.** The later ERH statement covers Dedekind zeta functions of all number fields, and Artin L-functions. There Frobenius is only a conjugacy class and does not act on the infinite places. A definition built on commuting ψ_p cannot be the whole story. Alpöge's "automorphy via a particular converse theorem" may be how that gap is crossed.
- **Heights of curves.** Nothing here touches abc or Mordell.
- **Second proof.** All of this is the first proof. The second is only said to be Stepanov-style.

## 7. The rank-one toy (`toy.py`)

**Local.** For a Jacobi sum of exponents a, b mod N at a prime above p, the valuation is the number of cyclic base-p carries in k + l, with k = a(q−1)/N. This equals the weight sum over the Frobenius orbit, Σ_i ⌊{a p^i/N} + {b p^i/N}⌋, in all 7,740 cases tried. This is Stickelberger; the check only confirms the dictionary.

**Global.** Take a weight w on (ℤ/N)^× and Q = ∏_{m ≤ X} m^{w(m)}. Then v_p(Q) = Σ_j Σ_b w(p^j b)·#{m ≤ X/p^j, m ≡ b}: the prime p reads the weight at the leg it moves b to, as in `primeSum`. Verified at every prime for three weights with X = 300,000.

**What the product formula gives.**

| Weight | log\|Q\| | Σ \|v_p\| log p | θ(X; w) |
|---|---:|---:|---:|
| N = 5, real character | −0.48 | 197,440 | −679 |
| N = 7, leg 1 minus leg 3 | 8.41 | 118,437 | 33 |
| N = 12, character with kernel {1, 5} | −12.85 | 313,360 | −324 |

The cancellation is enormous and exact, but the resulting identity is Σ_k S(k)·[θ(X/k; w) − θ(X/(k+1); w)] = O(log X), with S the partial sums of w. That is Chebyshev's relation twisted by w (log = Λ ∗ 1). It does not isolate θ(X; w), which stays at size √X.

**Why rank one is not enough.** The valuations are signed and linear in the weights: they are periodic step functions of X/p and never a cutoff. The first proof's weight is max(a/p − w, 0), which cuts the sum off at p ≤ a/w and turns it into a Riesz mean. The max is an integrality statement about a lattice of forms (a gain cannot be negative), and a single number has no such constraint. So the Frobenius-on-legs structure alone reproduces Stickelberger and Chebyshev. The content of the proof is in what rank one lacks: integral lattices of forms, and a chain of m lifts sharing one error.

## 8. Which lattice carries the cutoff?

**Columns.** A column is a level-fixed algebraic form on the initial unitary space X₀ of weight (κ,0). For a chosen embedding into ℂₚ the integral columns are exactly those whose Weyl gauge is at most one at every argument. The κ in this definition is a Young-diagram multiplicity. It is unrelated to the canonical-lift residue in the Legendre experiment. [ColumnDefs, `Column`](../../grh-compact/src/New/Columns/ColumnDefs.lean) · [CrudeModularData, `integralColumns`](../../grh-compact/src/New/Exchange/CrudeModularData.lean)

**The local comparison.** Write w for the nominal weight and [t]₊ = max(t,0). For y ≤ a the precise contribution of p to the prime sum is 2 log(p) times

```text
ask_p(y,σ) = (1 − χ_K(p))/2 · Σ [y/pᵉ − w(−pᵉσ)]₊ ,
                               e ≥ 1, e odd or p = d.
```

The factor before the sum is 0, 1 or ½ at split, inert or ramified primes respectively. For an inert prime, each active partner supplies its own weight. The source obtains the positive part by bounding how many derivatives at σ can couple to derivatives at the partner. If Y units are available and at most W can pair, the uncoupled amount is Y − min(Y,W) = [Y−W]₊. The matrix calculation also accounts for other column heights, collisions and losses. For inert p the formal normal form has exponent two in S − S^(p²) and a unit coefficient on S^(p+1). The local input is therefore identifiable even without a Gaussian scalar. [LiveSum, `localAsk`, `couplingCount`](../../grh-compact/src/New/Curve/LiveSum.lean) · [FormalParameter, `exists_formal_parameter`](../../grh-compact/src/New/Curve/FormalParameter.lean) · [JetDivisibility, `norm_schurJet_le`](../../grh-compact/src/New/Curve/JetDivisibility.lean) · [JetExponentBound, `le_jetExponent`](../../grh-compact/src/New/Columns/JetExponentBound.lean) · [SizeEstimates, `primeSum_eq_sum_localAsk`](../../grh-compact/src/New/Columns/SizeEstimates.lean)

Summing the asks across the top places and the k weighted directions gives the predicted gain for m lifts. Put Gₚ = gain(p) at small nonsplit primes and 0 elsewhere, and Eₚ = allowedLoss(p). For every integer β < Gₚ − Eₚ + 1, there is a local submodule S with index dividing pˡ and l ≤ Eₚ dim(Column). On its ramified columns the chain Bμ is divisible by pᵝ for every good datum and twist of level prime to p. Here “ramified columns” refers to the source's level condition. This gives integrality on a controlled part of a space and leaves room for extra divisibility of an individual entry. [ChainValuation, `gaugeLe_chain`](../../grh-compact/src/New/Columns/ChainValuation.lean) · [LocalStatement, `exists_indexDvd_Bmu_divisible`](../../grh-compact/src/New/Columns/LocalStatement.lean)

**Rows.** On Y₀ the rows are the image of the idempotent e₀ on principal-level forms. The twisted lift Θ restricts to this space, where the squared volume is det(Θ*Θ). This full-space determinant factors into single-lift volumes and a controlled scalar. The final comparison uses the squared covolume of a nearly full independent family of lifted rows. Theorems A and B give a short family with bounded index. Theorem C bounds that same covolume from below, with an index penalty. Their combination gives m·remainder ≤ f a (log b)⁵. This is how the archive uses the local cutoff globally. It supplies no bound for the large-prime numerator of an individual Gaussian L(a,b). [GoodIdempotent, `rows`](../../grh-compact/src/New/Trace/GoodIdempotent.lean) · [RowVolume, `volume_iota_eq_prod_liftVolume`](../../grh-compact/src/New/Rows/RowVolume.lean) · [ShortAndEnough, Theorems A/B](../../grh-compact/src/New/Endgame/ShortAndEnough.lean) · [LongForms, Theorem C](../../grh-compact/src/New/Endgame/LongForms.lean) · [Main, `star_inequality`](../../grh-compact/src/New/Main.lean)

### The first admissible prime example

The smallest allowed N₀ is 18,480. At this modulus the first positive candidate for d is 9,239, which is prime. Thus K = ℚ(√−9239). The requirement that d be prime and 7 modulo 8 excludes ℚ(i) as K for every modulus. The larger field E does contain i since 4 divides N₁. Restricting to that subfield changes the character that selects primes. For example 29 splits in ℚ(i) and is inert in ℚ(√−9239), so its first-power term at a top with y = a is positive. The partner is thin because 29 ≢ 1 mod N₀, and a/29 > a/x₁. Conversely 7 is inert in ℚ(i) and splits in K. The record for the full chain also imposes large scale and rank conditions. [Different, `Parameters`](../../grh-compact/src/New/Data/Different.lean) · [AdmissibleData, `Data`](../../grh-compact/src/New/Data/AdmissibleData.lean)

For this K the first inert rational prime is 19. The Frobenius multiplier −19 has order 60 modulo N₀. For any admissible data with these parameters, a top σ has class 1 modulo N₀, while every thick place has class −1. For odd e, 19ᵉ ≡ 3 modulo 4. Thus −19ᵉσ cannot be thick. Put u = a/x₁. Every partner has weight u, and the actual top-place contribution is

```text
ask₁₉(a,σ) = a · Σ_{odd e ≥ 1} [19⁻ᵉ − 1/x₁]₊ .
```

At the input y/u = 19, 19² or 19⁴ the same definition gives ask₁₉(y,σ)/u = 0, 18 or 6876. The last value is (19³ − 1) + (19 − 1), with separate deductions at the two active powers. This computation evaluates a local term of the declared formula with symbolic admissible scales. The other parameters and the global row determinant have not been evaluated. The companion note checks what happens at the identical residue characteristic for the Gaussian curve. [Gaussian calculation and exact rerun](../eisenstein-kronecker/README.md)
