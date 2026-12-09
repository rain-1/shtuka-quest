# Hecke orbits conserve the height–conductor balance

**Status.** A candidate standalone note extracted from the reconstruction notebook (§§7–13). Part 1 is a short argument from classical facts, checked numerically in 19 cases; I have not found it stated in this form, but the literature search was shallow. Part 2 is a conjecture with data. Nothing here depends on the unreleased definitions.

## 1. The balance identity

Let E be an elliptic curve over Q, p an odd prime of good reduction, and T_p(E) the p+1 quotients E/C by subgroups of order p. Write λ_p = log p/(p+1).

**Gain (Autissier 2003).** The mean stable Faltings height over T_p(E) is h_F(E) + ½ log p − λ_p. So 2h_F gains (p−1)/(p+1)·log p, with no dependence on E.

**Cost.** Let B be the finite flat Z_p-algebra of the fibre of X_0(p) → X(1) over the point E (rigidified, e.g. by level 2), and L its generic fibre, the algebra of definition of the subgroups C. Then

- v_p(disc B) = p in every case;
- B is the maximal order unless E is ordinary and E mod p² is the canonical lift of E mod p, in which case the index is p and v_p(disc L) = p − 2.

So the normalised discriminant cost at p is (p/(p+1))·log p for the order, and the balance is

    cost − gain = +λ_p   (order B, always)
    cost − gain = +λ_p   (field L, non-canonical or supersingular)
    cost − gain = −λ_p   (field L, canonical lift mod p²)

**Why.** On the regular model of X_0(p) over Z_p the universal isogeny f : E → E/C and its dual give maps of Hodge bundles whose divisors D_C (where C is multiplicative) and D' (where C is étale) satisfy D_C + D' = (p). Kodaira–Spencer identifies the log dualising sheaf of X_0(p) with ω_E ⊗ ω_{E/C} and that of X(1) with ω_E², so the relative dualising sheaf of X_0(p) → X(1) is O(D'). Pulling back along the section over E:

- cost = D'·x = Σ_C deg(E[p]/C) = p,
- gain = (D' − D_C)·x = p − 1 (this is Autissier's computation),
- cost − gain = D_C·x = Σ_C deg C = 1.

Dividing by p+1 gives λ_p: Autissier's constant is the mean degree of the kernel, and it is exactly the amount by which a Hecke orbit fails to improve a Szpiro-type inequality after its field of definition is charged. The field statement follows because the fibre over an ordinary point is Z_p × Z_p[μ]/(φ(μ) − x) with φ the canonical Frobenius lift, φ' = p·unit, and φ is constant mod p² on residue discs. The sign flip is Gross's tameness criterion (E[p] is tame at p iff E is the canonical lift mod p²).

**Multiplicative p.** Three values occur for the compensated cost: 0, (1/(p+1))·log p and (p/(p+1))·log p, according to the Tate parameter (p-th power; p | v(q) with unit part not a p-th power; p ∤ v(q)). See notebook §12.

**Checks.** `mythos/run2.gp` (19 cases, p = 3, 5, 7): gains agree with (p−1)/(p+1)·log p to 19 digits; cost − gain = ±λ_p to all printed digits wherever 2 contributes nothing.

**What is not done.** A written proof at primes of bad reduction and at 2; composite level; number fields; a check of the regular-model statement against Deligne–Rapoport or Katz–Mazur rather than from memory.

## 2. A Wieferich-type conjecture for the moduli point

For p good ordinary let κ_p(E) = (x(E) − x(E_can))/p mod p, where x is a global coordinate on the moduli curve (λ here, or j) and E_can is the canonical lift of E mod p. Katz's "Wieferich past and future" formulates such conjectures for points of group schemes; its text does not treat the canonical-lift version.

**Conjecture.** For E over Q without CM, κ_p(E)/p is equidistributed in R/Z as p runs over ordinary primes. In particular #{p ≤ X : κ_p(E) = 0} ~ log log X.

**Proved here.** Exactly one of the p lifts of an ordinary residue mod p² has κ_p = 0 (notebook §10). The zero set is invariant under isogenies of degree prime to p. κ_p(λ) is computable in O(p) operations: φ_p(λ) ≡ λ^p(1 + 4pB/h) mod p² (notebook §10).

**Data.** `check.py` reruns the 204 pilot curves for 13 < p ≤ 5000 and counts each residue r = −6..6:

| Cohort | Expected per residue | Count at r = 0 | Range over the 13 residues | √n·D (Kolmogorov, p > 100) |
|---|---:|---:|---|---:|
| Quality ≥ 1.2 (102 curves) | 97.3 | 81 | 81–109 | 0.91 |
| Controls (102 curves) | 96.8 | 98 | 74–124 | 0.56 |

Zero is not distinguished from the other residues in either cohort. The 615-case replication (`experiments/isogeny-replication`) found 1,863 against 1,852 hits. Together these remove the evidence for any dependence of the zero count on abc quality.

**Open.** Whether abc, or the released height inequality, implies infinitely many primes with κ_p(E) ≠ 0, as Silverman showed for classical Wieferich primes. Silverman's argument uses the group structure of a^n − 1; the moduli version has none, and the obvious substitute (first-power prime factors of Φ_n(j, j)) needs abc with constants uniform in n.

## References

- P. Autissier, Hauteur des correspondances de Hecke, Bull. SMF 131 (2003).
- B. Gross, A tameness criterion for Galois representations associated to modular forms (mod p), Duke 61 (1990).
- N. Katz, Wieferich past and future.
- L. Finotti, Lifting the j-invariant: questions of Mazur and Tate.
