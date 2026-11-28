"""Exact, dependency-free checks for the six-copy collision supplement.

Run with Python 3.8 or newer: python scripts/check_moments.py
The Gauss-sum checks expand the basis coordinates before any square
completion, working in Q[z]/(1+z+...+z^(p-1)).
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial


def rising(d, n):
    value = 1
    for i in range(n):
        value *= d + i
    return value


def wick_polynomial():
    """Return the permanent divided by (2!)^3, in s and t=Re(B)."""
    rays = (0, 0, 1, 1, 2, 2)
    terms = Counter()
    for permutation in permutations(range(6)):
        edges = Counter((rays[i], rays[j]) for i, j in enumerate(permutation))
        pairs = [(0, 1), (1, 2), (2, 0)]
        currents = [edges[i, j] - edges[j, i] for i, j in pairs]
        assert len(set(currents)) == 1
        winding = currents[0]
        reciprocal_pairs = sum(min(edges[i, j], edges[j, i]) for i, j in pairs)
        terms[reciprocal_pairs, winding] += 1

    polynomial = Counter()
    for (s_power, winding), count in terms.items():
        if winding < 0:
            continue
        if winding > 0:
            assert terms[s_power, -winding] == count
        if winding == 0:
            polynomial[s_power, 0] += count
        elif winding == 1:  # B + conjugate(B) = 2t
            polynomial[s_power, 1] += 2 * count
        else:  # B^2 + conjugate(B)^2 = 4t^2 - 2s^3
            assert winding == 2
            polynomial[s_power, 2] += 4 * count
            polynomial[s_power + 3, 0] -= 2 * count
    return {degrees: Fraction(v, 8) for degrees, v in polynomial.items() if v}


def determinant_polynomial():
    """Formal Taylor recursion for the reciprocal Gram determinant."""
    # Each shift in (z1,z2,z3) contributes a polynomial in s,t to 1-det.
    shifts = {
        (1, 0, 0): {(0, 0): 1}, (0, 1, 0): {(0, 0): 1},
        (0, 0, 1): {(0, 0): 1},
        (1, 1, 0): {(0, 0): -1, (1, 0): 1},
        (1, 0, 1): {(0, 0): -1, (1, 0): 1},
        (0, 1, 1): {(0, 0): -1, (1, 0): 1},
        (1, 1, 1): {(0, 0): 1, (1, 0): -3, (0, 1): 2},
    }
    coefficients = {(0, 0, 0): {(0, 0): 1}}
    for index in product(range(3), repeat=3):
        if index == (0, 0, 0):
            continue
        total = Counter()
        for shift, multiplier in shifts.items():
            previous = tuple(i - j for i, j in zip(index, shift))
            for (r, q), v in coefficients.get(previous, {}).items():
                for (a, b), w in multiplier.items():
                    total[r + a, q + b] += v * w
        coefficients[index] = {k: v for k, v in total.items() if v}
    return coefficients[2, 2, 2]


def cyclotomic_equal(left, right):
    """Degree <p representatives agree iff they differ by a multiple of Phi_p."""
    return len(set(a - b for a, b in zip(left, right))) == 1


def scalar(p, c):
    return [c] + [0] * (p - 1)


def add(left, right):
    return [a + b for a, b in zip(left, right)]


def scale(v, factor):
    return [factor * coefficient for coefficient in v]


def ring_square(v):
    p = len(v)
    result = [0] * p
    for i, a in enumerate(v):
        for j, b in enumerate(v):
            result[(i + j) % p] += a * b
    return result


def chi(a, p):
    if a % p == 0:
        return 0
    return 1 if pow(a % p, (p - 1) // 2, p) == 1 else -1


def outcome_sums(p, a):
    """Sum 1,t,t^2 over all outcomes directly from the MUB phases."""
    first = [0] * p
    second = [0] * p
    for difference in range(p):
        # B = p^-2 sum_u z^(a*u^2 + difference*u); each difference
        # occurs exactly p^2 times as the three outcomes vary.
        raw = [0] * p
        for u in range(p):
            raw[(a * u * u + difference * u) % p] += 1
        real_twice = [raw[e] + raw[-e % p] for e in range(p)]
        first = add(first, real_twice)
        second = add(second, ring_square(real_twice))
    return [scalar(p, p**3), scale(first, Fraction(1, 2)),
            scale(second, Fraction(1, 4 * p**2))]


def check_prime(p, coefficients):
    # At p = 1 mod 4, this character sum represents the positive sqrt(p).
    character_sum = [chi(i, p) for i in range(p)]
    for a in range(1, p):
        sums = outcome_sums(p, a)
        assert cyclotomic_equal(sums[1], scalar(p, p))
        split = [0] * p
        if p % 4 == 1:
            split = scale(character_sum, Fraction(chi(2 * a, p), p))
        assert cyclotomic_equal(sums[2], scale(add(scalar(p, 1), split),
                                               Fraction(1, 2)))

        measured_q = [0] * p
        for (r, k), count in coefficients.items():
            measured_q = add(measured_q, scale(sums[k], Fraction(count, p**r)))
        measured_q = scale(measured_q, Fraction(8, rising(p, 6)))
        base = p**3 + 12*p**2 + 43*p + 32
        formula_q = scale(add(scalar(p, base), scale(split, 2)),
                          Fraction(8, rising(p, 6)))
        assert cyclotomic_equal(measured_q, formula_q)
        if p == 5:
            expected_q = add(scalar(p, Fraction(8, 225)),
                             scale(split, Fraction(1, 9450)))
            assert cyclotomic_equal(measured_q, expected_q)
            check_central_moment(measured_q, split)


def check_central_moment(triangular_moment, split):
    """Independent full expansion using the one-basis Dirichlet moments."""
    p = 5
    single = Fraction(2, p + 1)
    single_squared = Fraction(p*factorial(4) + p*(p-1)*factorial(2)**2,
                              rising(p, 4))
    single_cubed = Fraction(p*factorial(6) + 3*p*(p-1)*factorial(4)*factorial(2)
                            + p*(p-1)*(p-2)*factorial(2)**3, rising(p, 6))
    # All pairs are equivalent and sum_b C_b is identically two.
    pair = (2 * single - single_squared) / p
    repeated_pair = (2 * single_squared - single_cubed) / p
    mean = 3 * single
    raw_second = 3 * single_squared + 6 * pair
    variance = raw_second - mean**2
    assert mean == 1 and variance == Fraction(1, 70)
    class_independent = (3*single_cubed + 18*repeated_pair
                         - 3*mean*raw_second + 2*mean**3)
    full = add(scalar(p, class_independent), scale(triangular_moment, 6))
    assert cyclotomic_equal(full, scale(split, Fraction(1, 1575)))


def main():
    expected = {(0, 0): 1, (1, 0): 12, (2, 0): 27, (3, 0): 6,
                (0, 1): 16, (1, 1): 24, (0, 2): 4}
    coefficients = wick_polynomial()
    assert coefficients == determinant_polynomial() == expected
    print("All 720 Wick permutations and reciprocal-determinant coefficients agree.")
    for p in (3, 5, 7, 11, 13, 17, 19):
        check_prime(p, coefficients)
        print(f"p={p}: direct cyclotomic sums agree for every nonzero slope.")
    print("d=5: absolute product moments, variance and both central skew moments agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with standard Python; these checks require assertions enabled.")
    main()
