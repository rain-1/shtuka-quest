# Gaussian theta derivatives and the prime-sum cutoff

**Status.** Two independent rational recurrences agree on all 910 Gaussian values with a ≤ 24 and b ≤ 160 in the range below. The mixed derivatives of the classical Kronecker theta function give an exact interpretation of these values. The compact proof obtains a similar cutoff from a bound on matrix-valued jets. Its full lattice has additional field, partner-weight and index data. [Source audit, §8](../first-proof-frobenius/README.md)

## Objects

For 4 | a + b, b ≥ a + 4:

- e*(a,b) = Σ over nonzero λ ∈ ℤ[i] of λ̄^a / λ^b
- L(a,b) = (b−1)! · π^a · e*(a,b) / ϖ^(a+b), a rational number (ϖ = 2.622…, the lemniscate constant)

These are critical values of Hecke L-functions of ℚ(i), equivalently a-fold Maass–Shimura derivatives of Eisenstein series at the CM point i. For a = 0 they are Hurwitz numbers. `ek.py` computes them exactly (checked against Hurwitz numbers and three numerical lattice sums).

## Observation

At an inert prime p (p ≡ 3 mod 4, p > a):

| Regime | v_p(L(a,b)) | Cases exact |
|---|---|---|
| b > pa | ⌊(b−1)/p⌋ + ⌊(b−1)/p³⌋ + … − a | 1817 / 2108 |
| b = pa | −1 | 57 / 57 |
| b < pa | 0 | 17274 / 17483 |

At split primes p ≤ b the valuation is 0 in 8701 / 8991 cases.

The table shows a leading dependence on the positive part of b/p − a at inert p. The equality counts use the displayed integer predictor above the threshold. Some errors of −1 occur when b − pa = p + 1 or (p²−1) divides b − pa. The scan also finds excess numerator divisibility.

## Why this matters for the reading of the proof

In the compact proof, at an inert p each odd power pᵉ contributes [y/pᵉ − w(−pᵉσ)]₊ to the local ask, with a possibly different partner weight at each exponent. At p = d all positive exponents occur with coefficient ½. This is an exact definition. The inference from the data is narrower. Matching b to y and a to a partner weight recovers the first-power threshold in the Gaussian data. In the classical theta series the actual derivative orders are b−1 and a. [LiveSum, `localAsk`](../../grh-compact/src/New/Curve/LiveSum.lean) · [Bannai–Kobayashi, Theorem 2.11 and equation (4)](https://arxiv.org/pdf/0709.0640#page=3)

## Product formula accounting

log|L(a,b)| = Σ_p v_p·log p, split by type of prime:

| a | b | log\|L\| | inert p ≤ b | split p ≤ b | p = 2 | primes > b | Σ (b/p − a)₊ log p |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 0 | 160 | 497.6 | 294.6 | −9.8 | 106.7 | 106.0 | 337.9 |
| 1 | 159 | 493.6 | 212.5 | 3.4 | 108.8 | 169.0 | 239.9 |
| 4 | 156 | 481.9 | 140.7 | 2.6 | 105.4 | 233.3 | 137.4 |
| 8 | 160 | 499.0 | 105.3 | 0.0 | 107.4 | 286.3 | 95.7 |
| 24 | 160 | 501.9 | 64.0 | 0.0 | 106.7 | 331.2 | 32.2 |

The inert column sums the measured valuations. The rightmost column sums the first-power model. The two differ even at small primes. Large numerator primes also make a substantial contribution to these examples. Turning the product formula into a bound for the target prime sum would require quantitative control of both differences.

## What the proof must add

A single L-value has an uncontrolled large-prime cofactor. In the proof, local column divisibility lets a rational rescaling shorten the lifted rows, with an explicit index cost. Theorems A and B produce enough short rows to bound their lifted covolume above. Theorem C supplies a lower bound using twisted volumes. The comparison bounds the prime-sum remainder over m lifts. [ShortAndEnough](../../grh-compact/src/New/Endgame/ShortAndEnough.lean) · [LongForms](../../grh-compact/src/New/Endgame/LongForms.lean)

## Two lattice toys

**A. One weight, all jets (`lattice.py`).** Take the lattice M_k(ℤ) of level-one forms with integral q-expansion, basis E₄^(k/4−3j)·Δ^j, and the matrix of even Maass–Shimura jets at τ = i. For k = 120 (11 forms, jets up to order 58) the p-adic elementary divisors are exactly v_p((2j)!), j = 0..10, at every prime tested, split (5, 13, 17, 29, 37, 41) and inert (7, 11, 19, 23, 31, 43) alike.

- The large-prime cofactor is gone: the covolume is ∏ (2j)! up to powers of 2 and 3.
- The inert/split asymmetry is gone too. The product formula for this lattice is the factorial identity, which is Chebyshev over all primes.

The reason is that the matrix is triangular in the basis E₆^(2j)·E₄^m, which vanishes to order 2j at i.

**B. Blocks of Eisenstein–Kronecker numbers (`hankel.py`).** Determinants of L(a,b) with a ∈ {0, 4, …}, b in a progression. These keep the asymmetry (inert primes up to about b with positive valuation, split primes mostly −1 poles) but the large-prime part stays at 25–45% of log|det|, the same as for single entries.

**Conclusion.** Neither toy has both properties. A full-rank lattice at one weight has a clean covolume that sees every prime equally. Values across weights see only inert primes but keep an uncontrolled cofactor. The proof's lattices must sit between: not all forms of a weight (the columns are forms on a definite group, the rows cusp forms on an indefinite one, and "tops" restrict the places), with shortness at infinity as the second constraint that these toys ignore.

## Toy A on sublattices (`sublattice.py`): negative

Rows restricted to forms vanishing to order ≥ j₀ at the cusp (j₀ = 0, 2, 5, 8 of 11), columns to the first M even jets (M from the rank up to 30). In all 11 configurations and at all 16 primes tested (8 split, 8 inert, up to 61), the elementary divisors are v_p((2j)!) for j below the rank. No asymmetry, no dependence on j₀ or M.

So in Taylor-coefficient coordinates (jets divided by factorials) every one of these lattices is unimodular at every prime tested. Toy A only records that the expansion at the CM point is integral. Cusp vanishing does not interact with it.

**What this locates.** The lattice is featureless, yet the Eisenstein vectors inside it have jets of valuation (b/p − a)₊ at inert p. The asymmetry is therefore a property of particular vectors, Hecke eigenforms with CM-type L-values, and not of the ambient lattice or of any sublattice cut out by vanishing conditions. That matches the proof's vocabulary: its lattices are spanned by theta lifts, and its local input is that "a Frobenius-twisted Hecke operator has small elementary divisors".

## Toy C: jets of CM theta series (`theta.py`, `theta_analyse.py`)

θ_m(τ) = Σ_{λ ∈ ℤ[i]} λ^(4m)·e^(πiτ|λ|²), weight 4m + 1, the theta lift of the Hecke character λ^(4m). S[m][n] is its n-th Maass–Shimura jet at τ = i, computed exactly in ℚ[E₂, θ₂⁴, θ₄⁴]·θ₃² for m ≤ 8, n ≤ 40 (the derivation was checked against q-series). By Rodriguez-Villegas–Zagier such jets are square roots of central Hecke L-values.

- **Onset at inert p.** For p = 7, 11, 19, 23, 31 the first jet with positive valuation in row m is at 4m + n = 2p, in every row where that is in range (25 rows). The threshold is on the sum of the two weights, not on a ratio as for Eisenstein–Kronecker numbers. Beyond the onset the valuations grow slowly and are not monotone; I have no formula.
- **Split primes.** At 5 and 13 every one of the 189 nonzero entries is a unit. Larger split primes do divide some entries (238 hits below 3000), mostly with valuation 2.
- **Cofactor.** Single entries still carry primes above 3000 worth 20–80 in log.
- **Blocks.** Determinants of rows m < r against jets 0, 2, …, 2r − 2 have no prime factor above 3000 for r = 3, 5, 7, 9, but they contain large powers of the split prime 5 (5³⁹ for r = 9) and stray primes like 521 and 683. Blocks starting at jet 20 have large cofactors again (125 and 257 in log).

So theta lifts show an inert-prime threshold of their own, and low-jet blocks are nearly smooth, but no block tested is both smooth and inert-only.

## Where the toys stop

Four toys, one pattern: integrality at supersingular primes is easy to see on single CM values (Eisenstein: (b/p − a)₊; theta: onset at 4m + n = 2p), and a smooth covolume is easy to get from a full lattice, but not both together. What these toys cannot imitate is the proof's second lattice (rows on an indefinite group) and the upper bound on the covolume from shortness at infinity. Further progress needs the actual definitions in `Columns/` and `Rows/`, not more toys.

## Reconstructing the scalar directly from theta

Scale the Gaussian period lattice to Γ = ϖℤ[i], so g₂ = 4 and g₃ = 0. Let σ be the Weierstrass sigma function. Square symmetry kills the quadratic correction to the reduced theta. Set Θ(z,w) = σ(z+w)/(σ(z)σ(w)). After subtracting 1/z + 1/w, its derivative of orders (b−1,a) at the origin is (−1)^(a+b−1)L(a,b). Indeed the coefficient in Bannai–Kobayashi's equation (4) is (−1)^(a+b−1)e*_{a,b}(Γ)/(Aᵃa!), with A = ϖ²/π. Multiplying by (b−1)!a! and changing scale from Γ to ℤ[i] gives exactly the normalization used here. [Bannai–Kobayashi, Theorem 2.11](https://arxiv.org/pdf/0709.0640#page=6)

To verify the numbers without the modular-form recurrence, compute the sums Gₘ of Γ from ℘″ = 6℘² − 2. Expand log(σ(z)/z) = −Σ Gₘ zᵐ/m over positive multiples of four, then form the ratio defining Θ. All 910 mixed jets agree with `ek.py`. This also reproduces all four counts in the table from scratch. Run `python3 notes/eisenstein-kronecker/check_cutoff.py` from the repository root. [Exact check](check_cutoff.py)

At p = 19 the first four Gₘ (m = 4, 8, 12, 16) are 19-integral. The next is G₂₀ = 2/118096875, of valuation −1. Its effect can be read before computing the full mixed jet. The coefficient of w in Θ is (ζ′(z) + ζ(z)²)/2, where ζ = σ′/σ. Its z¹⁸ coefficient is −21G₂₀/2 plus products of the earlier integral Gₘ. Multiplication by 18! preserves its valuation. Thus the boundary value L(1,19) = 6465650688/19 has valuation −1 for a visible reason at degree p+1. At a top place of the admissible field with d = 9239 the normalized ask at y/w = 19 is exactly zero. Even beyond the boundary, v₁₉(L(1,39)) = 0 while [39/19−1]₊ = 20/19 and [(39−1)/19−1]₊ = 1. This rules out simply taking the integer part or shifting to the derivative order as a universal valuation formula. The proof's divisibility theorem allows losses and applies to a different family of jets. [Worked top-place calculation](../first-proof-frobenius/README.md)

The table cannot test the higher Frobenius partners of the compact proof: for all of its allowed nonsplit primes p ≥ 13, p³ exceeds the largest b = 160. The Gaussian integer predictor also subtracts a once after summing floors. The actual proof subtracts each partner's weight inside each active positive part. For example, at the Gaussian-only p = 3 with (a,b) = (1,79), the valuation and integer predictor are 27. The constant-weight real ask is 736/27. [Exact check](check_cutoff.py)

**What the literature establishes.** In the Bernoulli–Hurwitz slice a = 0 our normalization gives L(0,b) = BH(b)/b for this model, by the Laurent expansion of ℘. For inert p ≥ 7 and a Gaussian integer u prime to p, Katz's smoothed bound gives vₚ((1−uᵇ)L(0,b)) ≥ ⌊(b−2)p/(p²−1)⌋. Here the omitted factor 1−p^(b−2) and the period unit have valuation zero. The slope p/(p²−1) is the sum of the odd inverse powers of p. All 920 checks for u = 2 and 7 ≤ p < 200 passed. This result gives a one-variable lower bound; the two-variable equality counts remain empirical. The 2007 survey's Theorem 4.3 concerns ordinary p, and Remark 4.4 discusses unbounded coefficients in the supersingular case. [Bannai–Kobayashi, *Integral structures on p-adic Fourier theory*, §5, Theorem 5.1](https://arxiv.org/pdf/0804.4338#page=21) · [Bannai–Kobayashi, 2007 survey, §4](https://arxiv.org/pdf/0709.0640#page=10)
