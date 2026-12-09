# Shtuki reconstruction: where it stands

Written 9 December 2026. This is a summary of an attempt to guess what Alpöge's announced "absolute shtuka" is from public material only. The definition has not been released. Nothing here recovers it.

## Verdict

We did not find the object, and I do not think it can be found from what is public. What we have is a list of things it must do, a few small results that stand without it, and a reading of the first GRH proof that should make the real definition quick to recognise.

## What the object has to supply

Every reconstruction we tried ended with both sides of an estimate computing the same number. From those failures, the missing ingredient has three parts:

1. **A chain.** A sequence of maps where each step adds divisibility at bad primes counted once per prime (the radical), not with multiplicity (the discriminant).
2. **An independent archimedean bound** on the chained object in terms of the height of the cotangent line.
3. **A controlled index** that absorbs small primes, where local profiles are irregular.

The first GRH proof has all three: a chain of about √x theta lifts, a covolume bounded from both sides, and an explicit allowed loss. On the four-pointed line (the abc setting) we found none.

## What is established

| Result | Status | Where |
|---|---|---|
| Hecke orbits on the Legendre family: height gain and conductor cost differ by exactly log p/(p+1) | Proved, with a conceptual argument on X₀(p) | `notes/hecke-balance` |
| Collision cokernel of the four-point jet lattice: order p^(r²h), exactly r generators, smallest invariant p^(h+v_p(r)), staircase profile iff p divides no hook-content number S_k(r) | Proved; 288 numerical checks pass; literature not searched | `notes/four-point-lattice` §5 |
| Eisenstein–Kronecker numbers of ℤ[i]: valuation about max(b/p − a, 0) at inert p, 0 at split p | Empirical over 910 exact values; a known lower bound exists for a = 0 (Katz); not a literal formula | `notes/eisenstein-kronecker` |
| First GRH proof: places of K(ζ) permuted by Frobenius; local term with first-power cutoff; Breuil–Kisin modules with legs along Frobenius orbits | Read from Lean definitions and docstrings; not rebuilt | `notes/first-proof-frobenius` |

## What was ruled out

- **High-quality abc triples are not special for canonical-lift primes.** A pilot suggested it; a 615-case replication with controls did not.
- **Primes permuting weighted places is not enough.** In rank one it gives Stickelberger and Chebyshev and nothing more.
- **A single CM value is not enough.** It sees inert primes but carries an uncontrolled large-prime cofactor.
- **A full lattice of forms is not enough.** Its covolume is smooth but treats split and inert primes alike.
- **ℚ(i) is not a model of the proof.** The proof's hypotheses exclude it; the smallest admissible field is ℚ(√−9239) with N₀ = 18480.
- **Raising jet order or applying Hecke correspondences is not a chain** in the sense above.

## My one guess, and its hole

The first proof's structure suggests a module over a base with commuting Frobenius lifts for all primes (as ℤ[ζ] has), with isomorphisms to its Frobenius pullbacks away from a set of legs. This fits the remark that Scholze's circle had related ideas. It cannot be the whole definition, because the later statements cover all number fields and Artin L-functions, where Frobenius does not act on the places. I have no evidence for it beyond the fit.

## When the real definition appears

Questions to put to it, in order:

1. What is the base, and does it carry Frobenius lifts at every prime or something weaker?
2. What are the legs, and do they specialise to the infinite places of K(ζ) in the first proof?
3. Where is the chain, and what plays the role of the lift length m?
4. Which two estimates are compared, and on which lattice?
5. On the four-pointed line, does the local term reduce to the rank-r collision cokernel of `notes/four-point-lattice`, and at which divisibility level?
6. How are non-abelian fields handled?

Then rerun the scripts in `notes/` against it. The collision-block theorem and the Hecke balance give exact numbers any correct local theory must reproduce.

## Open questions that do not depend on the definition

- Exact elementary divisors of the collision block when p < 2r − 1.
- Whether the two-variable valuation counts for Eisenstein–Kronecker numbers follow from Bannai–Kobayashi.
- A Wieferich-type conjecture for canonical lifts of the moduli point (`notes/hecke-balance`, part 2).

## Layout

- `shtuki-reconstruction.ipynb` — the main research notebook.
- `notes/` — one directory per result, each with a README and scripts.
- `experiments/isogeny-replication/` — the 615-case replication.
- `alpoge-41-statements/`, `grh-compact/` — the source material.
