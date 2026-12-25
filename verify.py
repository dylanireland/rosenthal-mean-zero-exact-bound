"""First check for the note "The exact Rosenthal-type bound for mean-zero random variables and 3 < p < 4".

This program knows only the statements and nothing of the proofs. Notation of the note:

  X_1, ..., X_n   independent, mean zero, S is their sum, A = sum E|X_i|^p, B = sum E|X_i|^2
  Z               standard normal,  G  normal with mean zero and the same covariance as S

A random variable is a list of pairs (value, probability). Values are real numbers, or complex numbers for vectors in the plane.

Python 3.8 or later, no packages:   python3 verify.py
"""
import random
from fractions import Fraction
from itertools import product
from math import cos, exp, gamma, isqrt, pi, sin, sqrt


def need(condition, text):
    if not condition:
        raise SystemExit("ERROR: " + text)


def normal_moment(p):
    """E|Z|^p"""
    return 2 ** (p / 2) * gamma((p + 1) / 2) / sqrt(pi)


def shifted_normal_moment(p, m, s):
    """E|m + s Z|^p for s > 0. All terms of this series (Kummer's function) are positive."""
    x = m * m / (2 * s * s)
    term = total = exp(-x)
    k = 0
    while term > 1e-18 * total or k < x:
        term *= ((p + 1) / 2 + k) * x / ((0.5 + k) * (k + 1))
        total += term
        k += 1
    return s ** p * normal_moment(p) * total


def plane_normal_moment(p, covariance):
    """E|G|^p for a normal vector in the plane. In polar coordinates one integral over the angle remains."""
    xx, yy, xy = covariance
    root = sqrt(((xx - yy) / 2) ** 2 + xy * xy)
    large, small = (xx + yy) / 2 + root, max(0.0, (xx + yy) / 2 - root)
    N = 400
    mean = sum((large * cos(pi * k / N) ** 2 + small * sin(pi * k / N) ** 2) ** (p / 2) for k in range(N)) / N
    return 2 ** (p / 2) * gamma(p / 2 + 1) * mean


# ------------------------------------------------------------------------------------------------- random examples

rng = random.Random(1970)


def random_variable(plane):
    """Two to four values, often with very different probabilities, mean zero."""
    k = rng.choice([3, 3, 4] if plane else [2, 2, 3])
    weights = [rng.random() ** rng.choice([1, 3, 6]) + 1e-4 for _ in range(k)]
    scale = exp(rng.uniform(-1.5, 1.5))
    values = [scale * (complex(rng.gauss(0, 1), rng.gauss(0, 1)) if plane else rng.gauss(0, 1)) for _ in range(k)]
    if not plane and k == 2:
        values = [scale * sqrt(weights[1] / weights[0]), -scale * sqrt(weights[0] / weights[1])]
    probabilities = [w / sum(weights) for w in weights]
    mean = sum(x * q for x, q in zip(values, probabilities))
    return [(x - mean, q) for x, q in zip(values, probabilities)]


def moment_of_sum(p, variables):
    """E|X_1 + ... + X_n|^p, all outcomes enumerated"""
    total = 0.0
    for outcome in product(*variables):
        value, probability = 0, 1.0
        for x, q in outcome:
            value += x
            probability *= q
        total += probability * abs(value) ** p
    return total


def family(plane, largest):
    n = rng.randint(1, largest)
    if rng.random() < 0.3:
        return [random_variable(plane)] * n
    return [random_variable(plane) for _ in range(n)]


def sums(p, variables):
    A = sum(q * abs(x) ** p for X in variables for x, q in X)
    B = sum(q * abs(x) ** 2 for X in variables for x, q in X)
    return A, B


def theorem_1():
    print("Theorem 1, random families of real variables with 2 < p <= 4:")
    count, closest = 20000, 0.0
    for i in range(count):
        p = 4.0 if i % 50 == 0 else rng.uniform(2, 4)
        X = family(False, 5)
        A, B = sums(p, X)
        value, bound = moment_of_sum(p, X), A + B ** (p / 2) * normal_moment(p)
        need(value <= bound * (1 + 1e-9), "Theorem 1, p = %r, X = %r" % (p, X))
        closest = max(closest, value / bound)
    print("  %d families, the largest quotient of E|S|^p and the bound is %.6f" % (count, closest))


def theorem_3():
    print("Theorem 3, random families of vectors in the plane with 2 < p <= 4:")
    count, first, second = 8000, 0.0, 0.0
    for i in range(count):
        p = 4.0 if i % 50 == 0 else rng.uniform(2, 4)
        X = family(True, 4)
        A, B = sums(p, X)
        covariance = [sum(q * f(x) for V in X for x, q in V) for f in
                      (lambda x: x.real ** 2, lambda x: x.imag ** 2, lambda x: x.real * x.imag)]
        value, normal, bound = moment_of_sum(p, X), plane_normal_moment(p, covariance), B ** (p / 2) * normal_moment(p)
        need(value <= (A + normal) * (1 + 1e-9), "Theorem 3, first inequality, p = %r, X = %r" % (p, X))
        need(normal <= bound * (1 + 1e-9), "Theorem 3, second inequality, p = %r, X = %r" % (p, X))
        first, second = max(first, value / (A + normal)), max(second, normal / bound)
    print("  %d families, largest quotients in the two inequalities: %.6f and %.6f" % (count, first, second))


def theorem_4a():
    print("Theorem 4(a), an additional symmetric summand Y with two or four values, 3 < p < 4:")
    count, closest = 8000, 0.0
    for _ in range(count):
        p = rng.uniform(3, 4)
        X = family(False, 4)
        A, B = sums(p, X)
        size, weight = [sqrt(B) * exp(rng.uniform(-2, 2)) for _ in range(2)], rng.choice([0.5, 0.5 * rng.random()])
        Y = [(size[0], weight), (-size[0], weight), (size[1], 0.5 - weight), (-size[1], 0.5 - weight)]
        value = moment_of_sum(p, X + [Y])
        bound = A + sum(q * shifted_normal_moment(p, y, sqrt(B)) for y, q in Y)
        need(value <= bound * (1 + 1e-9), "Theorem 4(a), p = %r, X = %r, Y = %r" % (p, X, Y))
        closest = max(closest, value / bound)
    print("  %d families, the largest quotient of E|Y+S|^p and the bound is %.6f" % (count, closest))


# ---------------------------------------------------------------------------- the convex second derivative, Lemma 6


def second_differences(p, x, h, k):
    """The second difference in the direction k of the second difference in the direction h of |x|^p, and the size of the terms.

    It is not negative for all x, h, k if and only if the second derivative of |x|^p in the direction h is a convex function of x."""
    terms = [(1, -2, 1)[i + 1] * (1, -2, 1)[j + 1] * abs(x + i * h + j * k) ** p for i in (-1, 0, 1) for j in (-1, 0, 1)]
    return sum(terms), sum(map(abs, terms))


def convex_second_derivative():
    print("Lemma 6, |x|^p in the plane has convex second derivatives for 3 <= p <= 4 (second differences in two directions):")
    count, smallest, control = 60000, 1.0, 1.0
    for i in range(count):
        x, h, k = (exp(rng.uniform(-2, 1)) * complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3))
        p = rng.choice([3.0, 4.0, rng.uniform(3, 4)])
        value, size = second_differences(p, x, h, k)
        need(value > -1e-13 * size, "convex second derivative, p = %r, x, h, k = %r" % (p, (x, h, k)))
        smallest = min(smallest, value / size)
        value, size = second_differences(2.5, x, h, k)
        control = min(control, value / size)
    need(control < -1e-3, "the control with p = 2.5")
    print("  %d triples, smallest relative value %.1e (control: %.1e for p = 2.5)" % (count, smallest, control))


# ------------------------------------------------------------------------------------- the bound is best possible


def nearly_normal(p, n, b, shift):
    """E|shift + S_n|^p, where S_n is the sum of n variables with the values +-(b/n)^(1/2)"""
    weights, w = [], 1.0
    for k in range(n // 2 + 1):             # binomial weights from the middle outwards, normalized at the end
        weights.append(w)
        w *= (n // 2 - k) / (n // 2 + k + 1)
    step, total, mass = 2 * sqrt(b / n), 0.0, 0.0
    for k, w in enumerate(weights):
        for sign in ((1, -1) if k else (1,)):
            total += w * abs(shift + sign * k * step) ** p
            mass += w
    return total / mass


def best_possible():
    print("Section 5 with A = B = 1: E|S_n+V|^p for n = 10, 100, 1000, 10000 and the bound 1 + E|Z|^p:")
    for p in (2.5, 3.0, 3.5, 4.0):
        row, bound = [], 1 + normal_moment(p)
        for n in (10, 100, 1000, 10000):
            a = b = 1.0
            for _ in range(200):
                a, b = 1 - n ** (1 - p / 2) * b ** (p / 2), 1 - a * n ** (2 - p)
            need(0 < a <= 1 and abs(b + a * n ** (2 - p) - 1) < 1e-12 and abs(n ** (1 - p / 2) * b ** (p / 2) + a - 1) < 1e-12, "a and b")
            rare = a * n ** -p
            row.append((1 - rare) * nearly_normal(p, n, b, 0) + rare * nearly_normal(p, n, b, n))
        print("  p = %.1f   %s   %.6f" % (p, "  ".join("%.6f" % x for x in row), bound))
        need(row == sorted(row) and 0 < bound - row[-1] < 0.3 * (bound - row[1]), "Section 5")
    need([round(1 + normal_moment(p), 4) for p in (3, 3.5, 4)] == [2.5958, 3.1501, 4], "the numbers in the introduction")


# --------------------------------------------------------------------- Theorem 4(b) for p = 7/2 with exact bounds

DIGITS = 10 ** 30


def root_bounds(m):
    """Rational numbers below and above the square root of the integer m"""
    r = isqrt(m * DIGITS ** 2)
    return Fraction(r, DIGITS), Fraction(r + 1, DIGITS)


def power_bounds(m, k):
    """Bounds for m^(k/2), k odd, m a positive integer"""
    low, high = root_bounds(m)
    factor = Fraction(m) ** ((k - 1) // 2)
    return factor * low, factor * high


def polynomial_bound():
    """For all real h:  |1+h|^(7/2) <= 1 + 7/2 h + 35/8 h^2 + 35/16 h^3 + h^4.

    With |1+h| = s^2 and s >= 0 both sides are polynomials in s. Coefficients are listed from the constant term upwards."""
    def times(a, b):
        c = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i + j] += x * y
        return c

    difference = {}
    for sign in (1, -1):
        h, power = [Fraction(-1), Fraction(0), Fraction(sign)], [Fraction(1)]
        total = [Fraction(0)] * 9
        for coefficient in (1, Fraction(7, 2), Fraction(35, 8), Fraction(35, 16), 1):
            for i, x in enumerate(power):
                total[i] += coefficient * x
            power = times(power, h)
        total[7] -= 1
        difference[sign] = total
    # 1+h = s^2: the difference is (s-1)^4 times a polynomial with positive coefficients
    quotient, rest = [Fraction(0)] * 5, difference[1][:]
    divisor = [1, -4, 6, -4, 1]
    for i in range(4, -1, -1):
        quotient[i] = rest[i + 4]
        for j in range(5):
            rest[i + j] -= quotient[i] * divisor[j]
    need(not any(rest) and min(quotient) > 0, "the polynomial for 1+h >= 0")
    # 1+h = -s^2: the difference is s^6 (s^2 - s + c) + positive terms, and 1 - 4c < 0
    d = difference[-1]
    need(d[8] == 1 and d[7] == -1 and 4 * d[6] > 1 and min(d[:6]) >= 0 and d[0] > 0, "the polynomial for 1+h < 0")


def theorem_4b():
    print("Theorem 4(b) for p = 7/2: Y has the values 2t and -t, X_1 has the values -2 and 1, probabilities 1/3 and 2/3:")
    polynomial_bound()
    first = None
    for t in range(2, 201):
        # E|Y+X_1|^p from below, all four outcomes
        left = sum(q * power_bounds(m, 7)[0] for m, q in ((2 * t - 2, 1), (2 * t + 1, 2), (t + 2, 2), (t - 1, 4))) / 9
        # E|X_1|^p from above
        A = (power_bounds(2, 7)[1] + 2) / 3
        # E|Y+2^(1/2)Z|^p from above: the polynomial with h = 2^(1/2) Z / Y, and E Z^2 = 1, E Z^4 = 3
        right = Fraction(0)
        for m, q in ((2 * t, Fraction(1, 3)), (t, Fraction(2, 3))):
            right += q * (power_bounds(m, 7)[1] + Fraction(35, 8) * 2 * power_bounds(m, 3)[1] + 12 / root_bounds(m)[0])
        if left > A + right and first is None:
            first = t
        need(first is None or left > A + right, "Theorem 4(b)")
        if t in (50, 100, 200):
            print("  t = %3d: E|Y+X_1|^p - E|X_1|^p - E|Y+2^(1/2)Z|^p is at least %.4f" % (t, float(left - A - right)))
    need(first is not None and first <= 50, "Theorem 4(b)")
    print("  With these bounds it is positive for all integers t from %d to 200." % first)
    rational = Fraction(35, 8) / 3 * (2 - root_bounds(2)[1]) * root_bounds(200)[0] - 96 / root_bounds(200)[0]
    need(abs(rational - Fraction("5.29")) < Fraction("0.005") and abs(A - Fraction("4.44")) < Fraction("0.005"), "the numbers after the proof")


# ------------------------------------------------------------------------------------------- the integral formula


def integral_formula():
    print("Formula (2) in dimension 1 for constants x, c = -Gamma(p+1) sin(pi p/2) / pi:")
    for p in (2.3, 3.0, 3.5, 3.8):
        c = -gamma(p + 1) * sin(pi * p / 2) / pi
        for x in (0.7, 2.0):
            low, high, N = 1e-3 / x, 4000.0, 400000
            ratio = (high / low) ** (1 / N)
            total, t = 0.0, low * sqrt(ratio)
            for _ in range(N):              # midpoint rule for log t
                total += (cos(t * x) - 1 + (t * x) ** 2 / 2 if t * x > 0.02 else (t * x) ** 4 / 24) * t ** -p
                t *= ratio
            total *= (ratio - 1) / sqrt(ratio)
            total += x ** 4 / 24 * low ** (4 - p) / (4 - p)                                    # t < low
            total += x ** 2 / 2 * high ** (2 - p) / (p - 2) - high ** -p / p                   # t > high
            need(abs(2 * c * total / x ** p - 1) < 1e-4, "formula (2), p = %r, x = %r" % (p, x))
    print("  relative error below 1e-4 for p = 2.3, 3, 3.5, 3.8 and x = 0.7, 2")


theorem_1()
theorem_3()
theorem_4a()
convex_second_derivative()
best_possible()
theorem_4b()
integral_formula()
print("CONFIRMED")
