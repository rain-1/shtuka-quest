"""Canonical Legendre branch mod p² and a matched scan of primitive abc triples.

Run python3 kappa_scan.py to reproduce kappa-scan.json. NumPy is required.
Use --point 3/8 --prime 7 for the canonical root and kappa of a single curve.
"""
from argparse import ArgumentParser
from array import array
from fractions import Fraction
from math import gcd, isqrt, log
from pathlib import Path
from random import Random
import json

import numpy as np


def primes_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    for n in range(2, isqrt(limit) + 1):
        if sieve[n]:
            sieve[n*n::n] = bytes((limit - n*n)//n + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


def radicals_to(limit):
    rad = array("I", [1]) * (limit + 1)
    for p in range(2, limit + 1):
        if rad[p] == 1:
            for n in range(p, limit + 1, p):
                rad[n] *= p
    return rad


def matched_triples(limit):
    rad = radicals_to(limit)
    # For rad(abc)^6 <= c^5 the two smallest component radicals satisfy
    # r1^18 <= limit^5 and r2^12 <= limit^5. Try both sums and differences.
    threshold = limit**5
    eligible = [n for n in range(1, limit + 1) if rad[n]**12 <= threshold]
    small = [n for n in eligible if rad[n]**18 <= threshold]
    cases = set()
    for u in small:
        for v in eligible:
            if gcd(u, v) != 1:
                continue
            for a, b in [(min(u,v), max(u,v)), (abs(u-v), min(u,v))]:
                c = a+b
                if a and c <= limit and (rad[a]*rad[b]*rad[c])**6 <= c**5:
                    cases.add((min(a,b), c))
    rng = Random(20261208)
    used = set()
    pairs = []
    for a, c in sorted(cases, key=lambda ac: (ac[1],ac[0])):
        radius = max(2, c//100)
        while True:
            candidates = [d for d in range(max(2*a+1,c-radius), min(limit,c+radius)+1)
                          if gcd(a,d) == 1 and rad[a]*rad[d-a]*rad[d] > d
                          and (a,d) not in used]
            if candidates:
                break
            if radius >= limit:
                raise ValueError(f"No control available for {(a,c)}")
            radius *= 2
        d = rng.choice(candidates)
        used.add((a,d))
        pairs.append(((a,c),(a,d)))
    return pairs


def canonical_branches(points, p):
    """For reduced rational points return status, canonical lambda mod p², kappa.

    p must be an odd prime <= 100000. Intermediates in the recurrence fit int64.
    All curves at one prime are evaluated in parallel.
    """
    if not 3 <= p <= 100000 or any(p % d == 0 for d in range(2, isqrt(p)+1)):
        raise ValueError("Expected an odd prime <= 100000")
    modulus = p*p
    residues = [None if (a*c*(c-a)) % p == 0 else a*pow(c,-1,modulus) % modulus for a,c in points]
    x = np.array([0 if v is None else v % p for v in residues], dtype=np.int64)
    m = (p-1)//2
    inv = [0,1]
    for n in range(2,p):
        inv.append(-(p//n)*inv[p % n] % p)
    prev, cur = np.zeros_like(x), np.ones_like(x)
    at_one, at_x = np.zeros_like(x), np.zeros_like(x)
    # cur is [u^i] ((1-u)(1-x*u))^(-1/2). Accumulate the two
    # evaluations of the correction to the canonical kernel polynomial.
    for i in range(m):
        term = cur*inv[2*i+1] % p
        at_one = (at_one+term) % p
        at_x = (at_x+term)*x % p
        num = ((2*i+1)*(1+x)*cur - 2*i*x*prev) % p
        prev, cur = cur, num*inv[2*i+2] % p
    answers = []
    for v, hasse, diff in zip(residues, cur, at_one-at_x):
        if v is None:
            answers.append(("bad", None, None))
        elif hasse == 0:
            answers.append(("supersingular", None, None))
        else:
            correction = 4*int(diff)*inv[int(hasse)] % p
            phi = pow(v,p,modulus)*(1+p*correction) % modulus
            answers.append(("ordinary", phi, ((v-phi) % modulus)//p))
    return answers


def run_scan(triple_limit, prime_limit, prime_start=3):
    pairs = matched_triples(triple_limit)
    # Quantity in each row is conditional on eligibility on both sides.
    rows = [dict(case=list(a), control=list(b), eligible=0, expected_count=0.,
                 expected_weight=0., case_hits=[], control_hits=[]) for a,b in pairs]
    points = [pt for pair in pairs for pt in pair]
    by_prime = []
    for p in primes_to(prime_limit):
        if p < prime_start:
            continue
        results = canonical_branches(points,p)
        eligible = case_hits = control_hits = 0
        for row, case, control in zip(rows, results[::2], results[1::2]):
            if case[0] != "ordinary" or control[0] != "ordinary":
                continue
            eligible += 1
            row["eligible"] += 1
            row["expected_count"] += 1/p
            row["expected_weight"] += log(p)/p
            if case[2] == 0:
                row["case_hits"].append(p)
                case_hits += 1
            if control[2] == 0:
                row["control_hits"].append(p)
                control_hits += 1
        by_prime.append([p,eligible,case_hits,control_hits])
    return dict(triple_limit=triple_limit, prime_start=prime_start, prime_limit=prime_limit, pairs=rows,
                prime_columns=["p","eligible_pairs","case_hits","control_hits"], by_prime=by_prime)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--point", type=Fraction)
    parser.add_argument("--prime", type=int)
    parser.add_argument("--triple-limit", type=int, default=10**6)
    parser.add_argument("--prime-limit", type=int, default=5000)
    parser.add_argument("--prime-start", type=int, default=3)
    parser.add_argument("--output", type=Path, default=Path("kappa-scan.json"))
    args = parser.parse_args()
    if args.point is not None or args.prime is not None:
        if args.point is None or args.prime is None:
            parser.error("--point and --prime must be supplied together")
        print(canonical_branches([(args.point.numerator,args.point.denominator)],args.prime)[0])
    else:
        if not (2 <= args.triple_limit <= 10**7 and 3 <= args.prime_start <= args.prime_limit <= 100000):
            parser.error("Use 2 <= triple-limit <= 10^7 and 3 <= prime-limit <= 100000")
        result = run_scan(args.triple_limit,args.prime_limit,args.prime_start)
        args.output.write_text(json.dumps(result, indent=1)+"\n")
        print(f"{len(result['pairs'])} pairs written to {args.output}")
