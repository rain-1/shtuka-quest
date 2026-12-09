"""Compare the Gaussian Kronecker-theta jets with the compact proof's local ask.

Run with python3 check_cutoff.py. The calculation uses exact rationals throughout.
"""

from fractions import Fraction
from math import comb, factorial, isqrt

from ek import L, val


def is_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def gaussian_eisenstein(max_weight):
    """G_m for the Gaussian period lattice scaled to g2 = 4, g3 = 0."""
    wp = {4: Fraction(1, 5)}  # coefficient of z^(m-2) in Weierstrass wp
    for m in range(8, max_weight + 1, 4):
        products = sum(wp[j] * wp[m - j] for j in range(4, m, 4))
        wp[m] = 6 * products / ((m - 2) * (m - 3) - 12)  # wp'' = 6 wp^2 - 2
    return {m: t / (m - 1) for m, t in wp.items()}


def gaussian_jets(max_a, max_b):
    """Use Theta = (1/z + 1/w) exp(log_ratio) with log_ratio from log(sigma(z)/z)."""
    eisenstein = gaussian_eisenstein(max_a + max_b)
    # w*d(log_ratio)/dw, indexed by w-degree, then z-degree
    terms = [[] for _ in range(max_a + 2)]
    for m, series in eisenstein.items():
        for j in range(1, min(m, max_a + 2)):
            i = m - j
            if i <= max_b:
                terms[j].append((i, -j * comb(m, j) * series / m))
    exp_ratio = {(0, 0): Fraction(1)}
    for j in range(1, max_a + 2):
        for i in range((-j) % 4, max_b + 1, 4):
            coefficient = sum(
                t * exp_ratio[i - u, j - v]
                for v in range(1, j + 1)
                for u, t in terms[v]
                if (i - u, j - v) in exp_ratio
            )
            if coefficient:
                exp_ratio[i, j] = coefficient / j
    values = {}
    for a in range(max_a + 1):
        for b in range(a + 4, max_b + 1):
            if (a + b) % 4 == 0:
                t = exp_ratio.get((b, a), 0) + exp_ratio.get((b - 1, a + 1), 0)
                values[a, b] = (-1) ** (a + b - 1) * factorial(a) * factorial(b - 1) * t
    return values


def odd_floor_sum(b, p):
    power = p
    total = 0
    while power <= b - 1:
        total += (b - 1) // power
        power *= p * p
    return total


def thin_ask(y, weight, p):
    """localAsk for an inert prime when every active partner has the same positive weight."""
    assert weight > 0
    total = Fraction(0)
    power = p
    while y > power * weight:
        total += Fraction(y, power) - weight
        power *= p * p
    return total


def main():
    n0 = 18480
    d = n0 // 2 - 1
    assert is_prime(d)
    primes = [p for p in range(2, 200) if is_prime(p)]
    p = next(p for p in primes if pow(p, (d - 1) // 2, d) == d - 1)
    order = next(k for k in range(1, n0) if pow(-p, k, n0) == 1)
    assert (p, order) == (19, 60)
    assert all(pow(p, e, n0) != 1 for e in range(1, 2 * order, 2))
    print(f"N0={n0}, d={d}, first inert p={p}, order(-p mod N0)={order}")
    for prime in (7, 19, 29):
        character = pow(prime, (d - 1) // 2, d)
        field_sign = -1 if character == d - 1 else character
        gaussian_sign = 1 if prime % 4 == 1 else -1
        print(f"p={prime}: character for K = {field_sign}, Gaussian character = {gaussian_sign}")
    for y in (p, p**2, p**4):
        print(f"top at {p}, y / thin weight = {y}: ask / thin weight = {thin_ask(y, 1, p)}")

    values = gaussian_jets(24, 160)
    for indices, value in values.items():
        assert value == L(*indices), indices
    print(f"{len(values)} mixed jets agree with the modular-form recurrence")
    print(f"L(1,19) = {values[1, 19]}, v_19 = {val(values[1, 19], 19)}")
    print(f"v_19(L(1,39)) = {val(values[1, 39], 19)}, ask = {thin_ask(39, 1, 19)}")
    print(f"odd-power ask at (y,w,p)=(79,1,3): {thin_ask(79, 1, 3)}")
    print(f"Gaussian integer predictor: {odd_floor_sum(79, 3) - 1}, v_3 = {val(values[1, 79], 3)}")

    counts = {k: [0, 0] for k in ('above', 'boundary', 'below', 'split')}
    for (a, b), value in values.items():
        for p in primes:
            if p % 4 == 3 and p > a:
                if b > p * a:
                    group, prediction = 'above', odd_floor_sum(b, p) - a
                elif b == p * a:
                    group, prediction = 'boundary', -1
                else:
                    group, prediction = 'below', 0
            elif p % 4 == 1 and p <= b:
                group, prediction = 'split', 0
            else:
                continue
            counts[group][0] += val(value, p) == prediction
            counts[group][1] += 1
    for group, (matches, total) in counts.items():
        print(f"{group}: {matches}/{total}")

    checked = 0
    for (a, b), value in values.items():
        if a != 0:
            continue
        for p in primes:
            if p < 7 or p % 4 != 3:
                continue
            # Katz's smoothed Bernoulli-Hurwitz bound, with auxiliary element 2.
            lower_bound = (b - 2) * p // (p * p - 1)
            assert val((1 - 2**b) * value, p) >= lower_bound, (b, p)
            checked += 1
    print(f"Katz's one-variable lower bound (smoothing by 2): {checked}/{checked}")


if __name__ == '__main__':
    main()
