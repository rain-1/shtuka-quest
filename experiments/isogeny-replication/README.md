# Canonical-branch replication

From this directory run `sh reproduce.sh` with Python 3, NumPy, SymPy, GNU sha256sum and an OpenMP-capable g++. The script regenerates the cohort and every curve–prime outcome, checks both against the original run by SHA-256, reproduces the two pilot scans, and prints the analysis. The full observed summary is in [results.txt](results.txt).

The case search is deterministic and non-exhaustive. It favors triples with two low-radical components and admits quality at least 1.2. In increasing (c,a) order, take 615 distinct sets of primes dividing the reduced j-denominator, excluding pilot case signatures. These sets are invariant under geometric isogeny, so unequal sets certify separation. For each case draw three controls with identical a and radical exceeding c, seeding the generator with 20261209. All realized height differences are within 1%. Controls also have unique signatures.

Each row of cohort.json contains the case followed by three controls, expressed as [a,c]. The signed-byte array status.bin is ordered by increasing odd prime through 10000, then by cohort row and position. Its codes are -1 for ineligible, 0 for ordinary nonhit, and 1 for ordinary hit.

For each case and prime, compare separately with each ordinary control when the case is ordinary. The 1,863 versus 1,852 pooled counts include repeated case observations. The stricter common-eligibility analysis counted 528 case hits and 1,581 control hits over three control positions. Approximate intervals use case clusters or case and prime clusters. These 615 larger, selected cases give limited information about height dependence.
