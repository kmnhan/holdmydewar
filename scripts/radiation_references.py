"""Analytical and independent quadrature solutions for steady radiation.

Only the standard library is used. No geometry, transport, finite element
or network code is shared with the solver.
"""

import math
from functools import cache

SIGMA = 5.670374419e-8
PI = math.pi


def root(fn, lo, hi):
    assert fn(lo) * fn(hi) <= 0
    for _ in range(80):
        mid = (lo + hi) / 2
        if fn(mid) * fn(lo) <= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def cone_zone_reference(eps=0.6, sigma=SIGMA):
    # Three isothermal diffuse zones. A reradiating wall has zero net
    # power. Its two space resistances are in series and parallel to the
    # direct space resistance between the coaxial disks.
    r, s, h = 0.075, 0.050, 0.075
    a, b = PI * r * r, PI * s * s
    u = r * r + s * s + h * h
    ab = a * 2 * s * s / (u + math.sqrt(u * u - 4 * r * r * s * s))
    g = ab + (a - ab) * (b - ab) / (a + b - 2 * ab)
    resistance = (1 / eps - 1) / a + 1 / g + (1 / 0.5 - 1) / b
    return (550**4 + resistance * 6000 * a / sigma) ** 0.25


def sphere_exact(sigma=SIGMA):
    return root(
        lambda q: sigma * ((1000 - 0.1 * q) ** 4 - (100 + q) ** 4) / 2.375 - q,
        0.0,
        900.0 / 1.1,
    )


def quadrature(n, lo=0.0, hi=1.0):
    """Independent Gauss–Legendre rule. No ray or FEM code is used."""
    for i in range(n):
        x = math.cos(PI * (i + 0.75) / (n + 0.5))
        for _ in range(20):
            a, b = 1.0, x
            for j in range(2, n + 1):
                a, b = b, ((2 * j - 1) * x * b - (j - 1) * a) / j
            derivative = n * (x * b - a) / (x * x - 1)
            step = b / derivative
            x -= step
            if abs(step) < 2e-15:
                break
        else:
            raise ArithmeticError("Legendre root failed to converge")
        yield (hi + lo + x * (hi - lo)) / 2, (hi - lo) / ((1.0 - x * x) * derivative**2)


def gradients(order):
    """Opposed black unit squares. Integrate both halves independently."""
    h = 0.25
    col = list(quadrature(order))
    left = right = moment = 0.0
    for lo in (0.0, 0.5):
        for x, wx in quadrature(order, lo, lo + 0.5):
            for y, wy in col:
                # Integration over the two transverse unit intervals
                # gives 2∫(1−v) dv / (c+v²)², from zero to one.
                c = h * h + (x - y) ** 2
                kernel = h * h / PI * math.atan(1.0 / math.sqrt(c)) / c**1.5
                q = (
                    wx
                    * wy
                    * SIGMA
                    * kernel
                    * ((300 - 200 * y) ** 4 - (100 + 200 * x) ** 4)
                )
                if lo == 0:
                    left += q
                else:
                    right += q
                moment += q * x
    return left, right, moment


def aperture_integrals(center, order=16, left=0.0, right=0.1):
    """Parallel-plane area integral using a transverse overlap and an
    analytical primitive in the opening's long coordinate. This does not
    use the rectangle corner formula or holdmydewar's guided estimator.
    """
    h = 0.005
    terms = []
    for lo, hi in [(0.0, 0.005), (0.005, 0.015)]:
        for v, w in quadrature(order, lo, hi):
            c = h * h + v * v
            overlap = min(0.01, 0.015 - v)
            terms.append((c, math.sqrt(c), w * 2 * overlap * h * h / (2 * PI * c)))
    area = moment = 0.0
    count = max(1, math.ceil((right - left) / 0.005))
    step = (right - left) / count
    for i in range(count):
        for x, w in quadrature(order, left + step * i, left + step * (i + 1)):
            a, b = x - center - 0.005, x - center + 0.005
            f = sum(
                k
                * (
                    b / (b * b + c)
                    - a / (a * a + c)
                    + (math.atan(b / d) - math.atan(a / d)) / d
                )
                for c, d, k in terms
            )
            area += w * f
            moment += x * w * f
    return area, moment


def aperture_reference(center, order=16):
    area, moment = aperture_integrals(center, order)
    p = SIGMA * 0.25 * (300**4 - 4**4) * area
    mean = 4 + p * (5 + moment / area / 0.002)
    return p, moment / area, mean


def fin_reference(order):
    """Temperature function, outward power and its centroid for a radiating fin.

    Set u = (T⁴ − Ta⁴)/(Tb⁴ − Ta⁴). Conductivity proportional to T³ makes u
    harmonic and the radiating face imposes a linear Robin boundary condition.
    Expand the constant base value u = 1 in the transverse cosine modes.
    """
    length, width, height = 0.100, 0.020, 0.001
    base, ambient, k, eps = 300.0, 40.0, 12.0, 0.8
    beta = 4 * eps * SIGMA * base**3 * height / k
    modes = []
    for n in range(order):
        # Solve for the offset from nπ to avoid subtracting nearly equal angles.
        arg = n * PI
        offset = root(lambda x, arg=arg: (arg + x) * math.tan(x) - beta, 0, PI / 2)
        z = arg + offset
        coeff = (-1) ** n * 4 * math.sin(offset) / (2 * z + math.sin(2 * offset))
        modes.append((z, coeff))

    def longitudinal(z, x):
        # cosh(z (L−x)/H) / cosh(z L/H) without overflow.
        a = z / height
        return (math.exp(-a * x) + math.exp(-a * (2 * length - x))) / (
            1 + math.exp(-2 * a * length)
        )

    @cache
    def temperature(x, z):
        if x == 0:
            return base
        u = math.fsum(
            c * math.cos(t * z / height) * longitudinal(t, x) for t, c in modes
        )
        return (ambient**4 + (base**4 - ambient**4) * u) ** 0.25

    # Integrate each mode analytically on the top face.
    total = math.fsum(
        c * math.cos(t) * math.tanh(t * length / height) / t for t, c in modes
    )
    moment = math.fsum(
        c * math.cos(t) * (1 - longitudinal(t, length)) / t**2 for t, c in modes
    )
    power = eps * SIGMA * width * height * (base**4 - ambient**4) * total
    return temperature, power, height * moment / total
