"""Second check for the note "The exact Rosenthal-type bound for mean-zero random variables and 3 < p < 4".

This program tests the single steps of the proofs. It shares no code with verify.py. Vectors are tuples of real numbers.

  Section 2   the integral formula for a centered Poisson variable, and formula (3)
  Lemma 6     the fourth derivative (exact, with fractions), and E|Y+S|^p <= E|Y+T|^p in dimension 1 and 2
  Lemma 7     |e^-u cos v - e^-w| <= w - u, with the two inequalities in its proof
  Lemma 8     cos x + cos y + F(xy/2) >= 0 with F(r) = e^-r - 1 + r, with the two cases of its proof
  Lemma 9     the inequality for one variable, and (6) for several variables
  Theorem 3   dimension 2, with another formula for the normal vector
  Lemma 10    the bounds for the remainder, and the proof of Theorem 4(b)
  Section 7   the bound for the norm of l_p in the plane, and examples for the norm of l_q with q > p

Python 3.8 or later, no packages:   python3 second_check.py
"""
import cmath
import math
import random
from fractions import Fraction as Q

R = random.Random(2015)
SMALL = 1e-9


class Largest:
    """Remembers the largest value of left - right for inequalities left <= right."""
    data = {}

    @classmethod
    def at_most(cls, name, left, right, slack=SMALL):
        if not left <= (right + slack * max(1.0, abs(right)) if slack else right):
            raise SystemExit("ERROR in %s: %r is not at most %r" % (name, left, right))
        old = cls.data.get(name, (0, -math.inf))
        cls.data[name] = (old[0] + 1, max(old[1], (left - right) / max(1.0, abs(right))))

    @classmethod
    def report(cls):
        for name, (count, value) in cls.data.items():
            print("  %-58s %7d tests, largest left - right %.2e" % (name, count, value))


def F(r):
    return math.expm1(-r) + r if r > 1e-5 else r * r / 2 - r ** 3 / 6


def Z_moment(p):
    return math.exp(p / 2 * math.log(2) + math.lgamma((p + 1) / 2) - math.lgamma(0.5))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def norm(a):
    return math.sqrt(dot(a, a))


def draw(d, k):
    """A random vector with mean zero in dimension d with k values: a list of (vector, probability)"""
    q = [R.expovariate(1) ** R.choice((1, 2, 4)) + 1e-3 for _ in range(k)]
    q = [x / sum(q) for x in q]
    size = 2 ** R.uniform(-2.5, 2.5)
    v = [[size * R.gauss(0, 1) for _ in range(d)] for _ in range(k)]
    mean = [sum(q[i] * v[i][j] for i in range(k)) for j in range(d)]
    return [(tuple(v[i][j] - mean[j] for j in range(d)), q[i]) for i in range(k)]


def convolve(laws, d):
    """The law of the sum, one summand after the other"""
    total = [((0.0,) * d, 1.0)]
    for law in laws:
        total = [(tuple(a + b for a, b in zip(x, y)), r * s) for x, r in total for y, s in law]
    return total


def moment(law, p):
    return math.fsum(q * norm(x) ** p for x, q in law)


# ---------------------------------------------------------------------------------------------------- Section 2


def log_integral(function, low, high, steps):
    """Integral of function(t) dt over (low, high), Simpson's rule for the variable log t"""
    h = (math.log(high) - math.log(low)) / steps
    total = 0.0
    for i in range(steps + 1):
        t = math.exp(math.log(low) + i * h)
        total += (1 if i in (0, steps) else 4 if i % 2 else 2) * function(t) * t
    return total * h / 3


def section_2():
    """A centered Poisson variable T with mean l: E|T|^p - l = 2c int (e^-u cos v - 1 + u) t^(-p-1) dt over t > 0."""
    for p, l in ((2.4, 0.8), (3.2, 1.3), (3.5, 0.5), (3.8, 2.0)):
        direct = math.fsum(math.exp(-l + n * math.log(l) - math.lgamma(n + 1)) * abs(n - l) ** p for n in range(120)) - l
        c = -math.gamma(p + 1) * math.sin(math.pi * p / 2) / math.pi

        def integrand(t):
            u, v = l * (1 - math.cos(t)), l * (math.sin(t) - t)
            return (F(u) - math.exp(-u) * (1 - math.cos(v))) * t ** (-p - 1)

        low, high = 0.01, 2000.0
        value = 2 * c * (log_integral(integrand, low, high, 200000) + l * l / 8 * low ** (4 - p) / (4 - p))
        Largest.at_most("Section 2, a centered Poisson variable", abs(value / direct - 1), 3e-3)


# ------------------------------------------------------------------------------------------------------ Lemma 6


def fourth_derivative(p, a, b, c):
    """D^4 f(x)[h,h,k,k] for f(x) = |x|^p, |x| = |h| = |k| = 1, a = <x,h>, b = <x,k>, c = <h,k>.

    |x+sh+tk|^p = (1+E)^(p/2) with E = 2as+2bt+s^2+t^2+2cst. The derivative is 4 times the coefficient of s^2 t^2."""
    E = {(1, 0): 2 * a, (0, 1): 2 * b, (2, 0): 1, (0, 2): 1, (1, 1): 2 * c}
    power, factor, total = {(0, 0): Q(1)}, Q(1), Q(0)
    for j in range(1, 5):
        new = {}
        for (i1, j1), x in power.items():
            for (i2, j2), y in E.items():
                if i1 + i2 <= 2 and j1 + j2 <= 2:
                    new[i1 + i2, j1 + j2] = new.get((i1 + i2, j1 + j2), 0) + x * y
        power = new
        factor = factor * (p / 2 - j + 1) / j
        total += factor * power.get((2, 2), 0)
    return 4 * total


def poisson_multiple(x, q):
    """The law of K x, where K is a Poisson variable with mean q <= 1"""
    law, weight, n = [], math.exp(-q), 0
    while weight > 1e-15:
        law.append((tuple(n * z for z in x), weight))
        n += 1
        weight *= q / n
    return law


def lemma_6():
    for _ in range(3000):
        p = 3 + Q(R.randint(0, 60), 60)
        a, b, c = (Q(R.randint(-30, 30), 30) for _ in range(3))
        g = (4 - p) / 2
        first = 1 - 2 * g * (a * a + b * b) + 4 * g * (1 + g) * a * a * b * b - 8 * g * a * b * c + 2 * c * c
        second = 1 - 2 * g * (a * a + b * b) + 4 * g * (1 - g) * a * a * b * b
        if fourth_derivative(p, a, b, c) != p * (p - 2) * first:
            raise SystemExit("ERROR in the formula for the fourth derivative")
        Largest.at_most("Lemma 6, lower bound for the fourth derivative", second, first, 0)
        Largest.at_most("Lemma 6, corners of the square", min(1, 1 - 2 * g, 1 - 4 * g * g), second, 0)
        Largest.at_most("Lemma 6, the corners are not negative", 0, min(1 - 2 * g, 1 - 4 * g * g), 0)
    for i in range(1200):
        d, p = 1 + i % 2, R.uniform(3, 4)
        X, Y = draw(d, R.randint(2, 3)), draw(d, R.randint(2, 3))
        shift = tuple(R.gauss(0, 2) for _ in range(d))
        Y = [(tuple(s + z for s, z in zip(shift, y)), q) for y, q in Y]
        # T is the sum of K_j x_j with independent Poisson numbers K_j with the means P(X = x_j)
        parts = [poisson_multiple(x, q) for x, q in X]
        left, right = moment(convolve([Y, X], d), p), moment(convolve([Y] + parts, d), p)
        Largest.at_most("Lemma 6, E|Y+X|^p <= E|Y+T|^p", left, right)


# ------------------------------------------------------------------------------------------------------ Lemma 7


def u_v_w(laws, t):
    u = v = w = 0.0
    for law in laws:
        for x, q in law:
            s = dot(t, x)
            u += q * 2 * math.sin(s / 2) ** 2
            v += q * math.sin(s)
            w += q * s * s / 2
    return u, v, w


def lemma_7():
    for _ in range(20000):
        s = 10 ** R.uniform(-1.5, 2)
        Largest.at_most("Lemma 7, (s - sin s)^2", (s - math.sin(s)) ** 2 / s ** 2, 2 / 3 * (math.cos(s) - 1 + s * s / 2))
        d = R.randint(1, 2)
        laws = [draw(d, R.randint(2, 4)) for _ in range(R.randint(1, 4))]
        t = tuple(R.gauss(0, 1) * 2 ** R.uniform(-1, 2) for _ in range(d))
        u, v, w = u_v_w(laws, t)
        Largest.at_most("Lemma 7, v^2 <= 4/3 w (w-u)", v * v, 4 / 3 * w * (w - u))
        Largest.at_most("Lemma 7", abs(math.exp(-u) * math.cos(v) - math.exp(-w)), w - u)


# ------------------------------------------------------------------------------------------------------ Lemma 8


def lemma_8_identities():
    """The polynomial identities in the proof, exact, for random fractions. Here s stands for pi^2, and m for pi^2/8."""
    for _ in range(300):
        a, b, z, s, m, theta, eta = (Q(R.randint(-99, 99), R.randint(1, 30)) for _ in range(7))
        pairs = (
            (-2 + 4 * (1 - a) ** 2 + 4 * (1 - b) ** 2, 2 + 4 * (a + b - 1) ** 2 - 8 * a * b),
            (2 + 4 * (2 * z - 1) ** 2 - 8 * z * z + s / 2 * z * z - 1, (8 + s / 2) * z * z - 16 * z + 5),
            (256 - 20 * (8 + s / 2), 96 - 10 * s),
            ((1 - eta) * (1 - (m - 1) * eta), 1 - m * eta + (m - 1) * eta ** 2),
            (theta ** 2 - 1 + 1 - m * eta + (m - 1) * eta ** 2 + m * m * (1 - theta / 2) ** 2 * eta,
             (1 + m * m * eta / 4) * theta ** 2 - m * m * eta * theta + (m - 1) * eta * (m + eta)),
            ((m * m * eta) ** 2 - 4 * (1 + m * m * eta / 4) * (m - 1) * eta * (m + eta),
             eta * (m ** 4 * eta - (4 + m * m * eta) * (m - 1) * (m + eta))),
            ((4 + m * m * eta) * (m + eta), 4 * m + (4 + m ** 3) * eta + (m * eta) ** 2),
            (m ** 4 - (m - 1) * (4 * m + 4 + m ** 3), m ** 3 - 4 * m * m + 4))
        if any(x != y for x, y in pairs):
            raise SystemExit("ERROR in the identities for Lemma 8")


def lemma_8():
    m, N, smallest = math.pi ** 2 / 8, 400, math.inf
    Largest.at_most("Lemma 8, discriminant in case 1", 96 - 10 * math.pi ** 2, -2)
    Largest.at_most("Lemma 8, m^3 - 4m^2 + 4 in case 2", m ** 3 - 4 * m ** 2 + 4, -0.2)
    for i in range(N + 1):
        for j in range(N + 1):
            x, y = math.pi * i / N, math.pi * j / N
            left = math.cos(x) + math.cos(y) + F(x * y / 2)
            Largest.at_most("Lemma 8", 0, left)
            if x >= math.pi / 2 and y >= math.pi / 2:
                z = math.sqrt(x * y) / math.pi
                bound = (8 + math.pi ** 2 / 2) * z * z - 16 * z + 5
                Largest.at_most("Lemma 8, case 1", bound, left)
                Largest.at_most("Lemma 8, the polynomial in case 1 is positive", 0.05, bound)
            elif x >= math.pi / 2:
                theta, eta = 2 - 2 * x / math.pi, 4 * y * y / math.pi ** 2
                Largest.at_most("Lemma 8, bound for cos x", theta ** 2 - 1, math.cos(x))
                Largest.at_most("Lemma 8, bound for cos y", 1 - m * eta + (m - 1) * eta ** 2, math.cos(y))
                if x * y / 2 < 2:
                    bound = (1 + m * m * eta / 4) * theta ** 2 - m * m * eta * theta + (m - 1) * eta * (m + eta)
                    Largest.at_most("Lemma 8, case 2", bound, left)
                    Largest.at_most("Lemma 8, the polynomial in case 2 is not negative", 0, bound)
    for _ in range(100000):
        x, y = 40 * R.random() ** 2, 40 * R.random() ** 2
        smallest = min(smallest, math.cos(x) + math.cos(y) + F(x * y / 2))
    Largest.at_most("Lemma 8, larger x and y", 0, smallest)


# ------------------------------------------------------------------------------------------ Lemma 9 and formula (6)


def lemma_9():
    for i in range(40000):
        laws = [draw(1, R.randint(2, 4)) for _ in range(1 if i % 2 else R.randint(2, 6))]
        t = 2 ** R.uniform(-2, 3)
        product, u, w = 1.0, 0.0, 0.0
        for law in laws:
            f = sum(q * cmath.exp(1j * t * x[0]) for x, q in law)
            product *= abs(f)
            u += 1 - f.real
            w += sum(q * (t * x[0]) ** 2 for x, q in law) / 2
        if len(laws) == 1:
            sign = 1 if cmath.phase(f) >= 0 else -1
            k = (math.pi - abs(cmath.phase(f))) / 2
            mean = sum(q * math.cos(sign * t * x[0] + k) for x, q in laws[0])
            Largest.at_most("Lemma 9, the identity", abs(abs(f) - f.real + 2 * math.cos(k) * mean), 0)
            r = 2 * w + k * k
            Largest.at_most("Lemma 9, Jensen inequality", -mean, -math.cos(math.sqrt(r)) if r < math.pi ** 2 else 1)
        name = "Lemma 9" if len(laws) == 1 else "formula (6), 2 to 6 variables"
        Largest.at_most(name, product - 1 + u, F(w))
    # one variable with two values: a systematic search
    for i in range(1, 200):
        for j in range(1, 100):
            a, b = 10 ** (-1.5 + 3 * i / 200), 10 ** (-1.5 + 3 * j / 100)          # values a and -b
            q = b / (a + b)
            f = q * cmath.exp(1j * a) + (1 - q) * cmath.exp(-1j * b)
            Largest.at_most("Lemma 9, two values", abs(f) - f.real, F(a * b / 2))


# ---------------------------------------------------------------------------------------- Theorem 3 in the plane


def plane_normal(p, laws):
    """E|G|^p with the hypergeometric series: with the eigenvalues L >= l of the covariance it is
    2^(p/2) Gamma(p/2+1) L^(p/2) F(-p/2, 1/2; 1; 1 - l/L)."""
    xx, xy, yy = (sum(q * x[i] * x[j] for law in laws for x, q in law) for i, j in ((0, 0), (0, 1), (1, 1)))
    trace, determinant = xx + yy, max(0.0, xx * yy - xy * xy)
    large = trace / 2 + math.sqrt(max(0.0, trace * trace / 4 - determinant))
    k, term, total, j = 1 - determinant / large ** 2, 1.0, 0.0, 0
    while j < 3000 and abs(term) > 1e-15:
        total += term
        term *= (j - p / 2) * (j + 0.5) / (j + 1) ** 2 * k
        j += 1
    return 2 ** (p / 2) * math.gamma(p / 2 + 1) * large ** (p / 2) * total


def theorem_3():
    for i in range(3000):
        p = 4.0 if i % 40 == 0 else R.uniform(2, 4)
        laws = [draw(2, R.randint(3, 4)) for _ in range(R.randint(1, 4))]
        A = sum(moment(law, p) for law in laws)
        B = sum(moment(law, 2) for law in laws)
        G = plane_normal(p, laws)
        Largest.at_most("Theorem 3 in the plane, first inequality", moment(convolve(laws, 2), p) / (A + G), 1)
        Largest.at_most("Theorem 3 in the plane, second inequality", G / (B ** (p / 2) * Z_moment(p)), 1)


# -------------------------------------------------------------------------------------- Lemma 10, Theorem 4(b)


def simpson_normal(function, reach=11.0, steps=2200):
    h, total = 2 * reach / steps, 0.0
    for i in range(steps + 1):
        z = -reach + i * h
        total += (1 if i in (0, steps) else 4 if i % 2 else 2) * function(z) * math.exp(-z * z / 2)
    return total * h / 3 / math.sqrt(2 * math.pi)


def section_6():
    for _ in range(30000):
        p, h = R.uniform(3, 4), R.choice((-1, 1)) * 10 ** R.uniform(-1.5, 2)
        rest = abs(1 + h) ** p - (1 + p * h + p * (p - 1) / 2 * h * h + p * (p - 1) * (p - 2) / 6 * h ** 3)
        Largest.at_most("Lemma 10, lower bound", 0, rest / h ** 4, 1e-8)
        Largest.at_most("Lemma 10, upper bound", rest / h ** 4, p * (p - 1) * (p - 2) / 3)
        Largest.at_most("Lemma 10, the constant 8", p * (p - 1) * (p - 2) / 3, 8)
    Y0, X1 = ((2, 1 / 3), (-1, 2 / 3)), ((-2, 1 / 3), (1, 2 / 3))
    print("Theorem 4(b), numerical values of E|Y+X_1|^p - E|Y+2^(1/2)Z|^p, the bound in the proof, and E|X_1|^p:")
    for p, tau in ((3.2, 5000), (3.3, 1000), (3.5, 31), (3.5, 200), (3.7, 60), (3.9, 100)):
        difference = 0.0
        for y, q in Y0:
            q0 = tau * y

            def change(h):              # |q0 + h|^p - |q0|^p without loss of digits
                r = h / q0
                return abs(q0) ** p * (math.expm1(p * math.log1p(r)) if r > -0.5 else abs(1 + r) ** p - 1)

            difference += q * sum(r * change(x) for x, r in X1)
            difference -= q * simpson_normal(lambda z: change(math.sqrt(2) * z))
        bound = p * (p - 1) * (p - 2) / 9 * (2 - 2 ** (p - 3)) * tau ** (p - 3) - 96 * tau ** (p - 4)
        A = sum(r * abs(x) ** p for x, r in X1)
        print("  p = %.1f, tau = %6d:  %9.4f  %9.4f  %8.4f" % (p, tau, difference, bound, A))
        Largest.at_most("Theorem 4(b), the bound in the proof", bound, difference, 1e-6)
        Largest.at_most("Theorem 4(b), the counterexample", A, difference, 0)
        if (p, tau) == (3.5, 200) and (round(bound, 2), round(A, 2)) != (5.29, 4.44):
            raise SystemExit("ERROR in the numbers after the proof of Theorem 4(b)")


# ---------------------------------------------------------------------------------------------------- Section 7


def section_7():
    for i in range(2000):
        p = R.uniform(2, 4)
        laws = [draw(2, R.randint(2, 4)) for _ in range(R.randint(1, 4))]

        def size(x):
            return abs(x[0]) ** p + abs(x[1]) ** p

        A = sum(q * size(x) for law in laws for x, q in law)
        B = sum(q * size(x) ** (2 / p) for law in laws for x, q in law)
        value = math.fsum(q * size(x) for x, q in convolve(laws, 2))
        Largest.at_most("Section 7, the norm of l_p in the plane", value / (A + B ** (p / 2) * Z_moment(p)), 1)
    # n vectors with the four values (+-a, +-a) and the norm n^(-1/2) in l_q, q > p: B = 1 and A = n^(1-p/2)
    n = 40
    coins = [((2 * k - n) / math.sqrt(n), math.comb(n, k) / 2 ** n) for k in range(n + 1)]
    for p in (3.0, 3.5, 4.0):
        for m in (8, 20, 200):                # q = m; for q = 200 the norm is nearly the maximum norm
            value = math.fsum(q * r * ((abs(x) ** m + abs(y) ** m) / 2) ** (p / m) for x, q in coins for y, r in coins)
            Largest.at_most("Section 7, the bound fails for q > p", n ** (1 - p / 2) + Z_moment(p), value, 0)


section_2()
lemma_6()
lemma_7()
lemma_8_identities()
lemma_8()
lemma_9()
theorem_3()
section_6()
section_7()
print("All inequalities, with the number of tests:")
Largest.report()
if [round(1 + Z_moment(p), 4) for p in (3, 3.5, 4)] != [2.5958, 3.1501, 4]:
    raise SystemExit("ERROR in the numbers in the introduction")
print("CONFIRMED")
