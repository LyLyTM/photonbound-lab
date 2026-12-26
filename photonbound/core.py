"""Photon-sphere bound on Lyapunov exponents of circular orbits in
Reissner-Nordstroem spacetime: an exact-arithmetic laboratory.

Units M = 1, q = Q/M in [0, 1], f(r) = 1 - 2/r + q^2/r^2.

Neutral timelike circular geodesics have the closed form

    lambda^2(r) = (6 r^2 - r^3 - 9 q^2 r + 4 q^4) / r^6

(coordinate-time radial Lyapunov exponent squared), derived here from
lambda^2 = -W''(r) / (2 tdot^2) with W = f (1 + L^2/r^2) and the circular
orbit values of L^2 and E^2 substituted.  It is a rational function, so for
rational r and q it is evaluated exactly with fractions.Fraction.

The unstable photon sphere sits at r_ph = (3 + sqrt(9 - 8 q^2)) / 2 with

    lambda_ph^2 = (r_ph - 1) (2 r_ph - 3) / (2 r_ph^4),

the outer horizon at r_+ = 1 + sqrt(1 - q^2), surface gravity
kappa = sqrt(1 - q^2) / r_+^2 and entropy bound 4 pi / (27 S) = 4 / (27 r_+^2).
Irrational quantities are evaluated with decimal.Decimal at 50 digits.

Charged particles (specific charge eps) are handled numerically: for given
(r, q, eps) the circular-orbit condition W'(r) = 2 eps q sqrt(W(r)) / r^2 is
solved for L^2 by bisection on a log grid, and
lambda^2 = U'' / (2 tdot^2) with U(r) = (E - eps q / r)^2 - W(r).

Only the Python standard library is used.
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import math

getcontext().prec = 50

D = Decimal


# ---------------------------------------------------------------- exact core

def lambda2_neutral(r, q):
    """Exact lambda^2 of a neutral timelike circular orbit (Fraction)."""
    r = Fraction(r)
    q = Fraction(q)
    return (6 * r * r - r ** 3 - 9 * q * q * r + 4 * q ** 4) / r ** 6


def lambda2_neutral_deriv(r, q):
    """Exact d(lambda^2)/dr = 3 (r^3 - 8 r^2 + 15 q^2 r - 8 q^4) / r^7."""
    r = Fraction(r)
    q = Fraction(q)
    return 3 * (r ** 3 - 8 * r * r + 15 * q * q * r - 8 * q ** 4) / r ** 7


def isco_polynomial(r, q):
    """r^3 - 6 r^2 + 9 q^2 r - 4 q^4; lambda^2 > 0 iff this is negative
    (for r outside the photon sphere).  ISCO is its largest root."""
    r = Fraction(r)
    q = Fraction(q)
    return r ** 3 - 6 * r * r + 9 * q * q * r - 4 * q ** 4


def f_metric(r, q):
    r = Fraction(r)
    q = Fraction(q)
    return 1 - 2 / r + q * q / (r * r)


def angular_momentum2(r, q):
    """L^2 of the neutral circular geodesic, exact Fraction."""
    r = Fraction(r)
    q = Fraction(q)
    fp = 2 / (r * r) - 2 * q * q / r ** 3
    return r ** 3 * fp / (2 * f_metric(r, q) - r * fp)


def lambda2_oracle(r, q):
    """Independent oracle: -W''(r)/(2 tdot^2) built from W = f(1+L^2/r^2)
    with L held fixed at its circular value.  Exact Fraction; must agree
    with lambda2_neutral everywhere it is defined."""
    r = Fraction(r)
    q = Fraction(q)
    f = f_metric(r, q)
    fp = 2 / (r * r) - 2 * q * q / r ** 3
    fpp = -4 / r ** 3 + 6 * q * q / r ** 4
    L2 = angular_momentum2(r, q)
    W = f * (1 + L2 / (r * r))
    Wpp = fpp * (1 + L2 / (r * r)) + L2 * (-4 * fp / r ** 3 + 6 * f / r ** 4)
    tdot2 = W / (f * f)  # E^2 = W at the circular orbit, tdot = E/f
    return -Wpp / (2 * tdot2)


# ------------------------------------------------------- Decimal quantities

def _sqrt_dec(x):
    return D(x).sqrt()


def r_photon(q):
    q = D(str(q))
    return (3 + (9 - 8 * q * q).sqrt()) / 2


def r_horizon(q):
    q = D(str(q))
    return 1 + (1 - q * q).sqrt()


def lambda_ph2(q):
    rp = r_photon(q)
    return (rp - 1) * (2 * rp - 3) / (2 * rp ** 4)


def kappa(q):
    q = D(str(q))
    return (1 - q * q).sqrt() / r_horizon(q) ** 2


def entropy_bound(q):
    """4 pi / (27 S) with S = pi r_+^2."""
    return D(4) / (27 * r_horizon(q) ** 2)


def isco_radius(q):
    """Largest root of the ISCO polynomial, bisection in Decimal."""
    q = D(str(q))

    def p(r):
        return r ** 3 - 6 * r * r + 9 * q * q * r - 4 * q ** 4

    lo, hi = r_photon(q), D(7)
    # p(lo) < 0 < p(hi) on the whole parameter range
    for _ in range(200):
        mid = (lo + hi) / 2
        if p(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def kappa_crossing_q():
    """q* where lambda_ph = kappa, bisection in Decimal."""
    lo, hi = D(0), D(1)
    for _ in range(200):
        mid = (lo + hi) / 2
        if lambda_ph2(mid) < kappa(mid) ** 2:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def lambda_ph2_max():
    """Maximise lambda_ph^2 over q in [0,1] by ternary search (Decimal)."""
    lo, hi = D(0), D(1)
    for _ in range(300):
        m1 = lo + (hi - lo) / 3
        m2 = hi - (hi - lo) / 3
        if lambda_ph2(m1) < lambda_ph2(m2):
            lo = m1
        else:
            hi = m2
    q = (lo + hi) / 2
    return q, lambda_ph2(q)


def kappa_violating_interval(q):
    """Radii on the unstable branch with lambda^2 > kappa^2, as (lo, hi)
    Decimals, or None.  lambda^2 decreases along the branch (checked in the
    census), so the violating set is an interval next to the photon sphere."""
    qd = D(str(q))
    kap2 = kappa(qd) ** 2
    if lambda_ph2(qd) <= kap2:
        return None
    lo, hi = r_photon(qd), isco_radius(qd)
    for _ in range(200):
        mid = (lo + hi) / 2
        val = (6 * mid * mid - mid ** 3 - 9 * qd * qd * mid + 4 * qd ** 4) / mid ** 6
        if val > kap2:
            lo = mid
        else:
            hi = mid
    return r_photon(qd), (lo + hi) / 2


# ------------------------------------------------------------------- census

def census(q_values, r_step=Fraction(1, 20)):
    """Exact census over rational q and rational r on the unstable branch.

    Returns dict of counts: points checked, violations of
    0 < lambda^2 < lambda_ph^2, of lambda^2 < entropy bound, of strict
    decrease (exact derivative sign), and the largest ratio
    lambda^2 / lambda_ph^2 seen (Decimal)."""
    out = {"points": 0, "bound_violations": 0, "entropy_violations": 0,
           "deriv_nonnegative": 0, "max_ratio": D(0)}
    for q in q_values:
        q = Fraction(q)
        lph = lambda_ph2(D(q.numerator) / D(q.denominator))
        ent = entropy_bound(D(q.numerator) / D(q.denominator))
        r = Fraction(3, 2)
        while r < 7:
            r += r_step
            # unstable branch: outside photon sphere <=> r^2-3r+2q^2 > 0 with
            # r > 3/2, and lambda^2 > 0 <=> ISCO polynomial < 0
            if r * r - 3 * r + 2 * q * q <= 0:
                continue
            if isco_polynomial(r, q) >= 0:
                continue
            lam = lambda2_neutral(r, q)
            lam_dec = D(lam.numerator) / D(lam.denominator)
            out["points"] += 1
            if not (0 < lam_dec < lph):
                out["bound_violations"] += 1
            if not lam_dec < ent:
                out["entropy_violations"] += 1
            if lambda2_neutral_deriv(r, q) >= 0:
                out["deriv_nonnegative"] += 1
            ratio = lam_dec / lph
            if ratio > out["max_ratio"]:
                out["max_ratio"] = ratio
    return out


# --------------------------------------------------------- charged particles

def charged_circular(q, eps, r):
    """All circular orbits of a particle with specific charge eps at radius
    r (floats).  Returns list of (L^2, lambda^2); lambda^2 > 0 is unstable.
    Sign convention: X = E - eps q / r, X^2 = f (1 + L^2/r^2)."""
    f = 1 - 2 / r + q * q / r ** 2
    fp = 2 / r ** 2 - 2 * q * q / r ** 3
    fpp = -4 / r ** 3 + 6 * q * q / r ** 4
    if f <= 0:
        return []

    def g(L2):
        W = f * (1 + L2 / r ** 2)
        Wp = fp + L2 * (fp / r ** 2 - 2 * f / r ** 3)
        return Wp - 2 * eps * q * math.sqrt(W) / r ** 2

    sols = []
    prev = None
    for i in range(-80, 241):
        L2 = 10 ** (i / 20)
        gv = g(L2)
        if prev is not None and prev[1] * gv < 0:
            a, b = prev[0], L2
            for _ in range(100):
                m = (a + b) / 2
                if g(a) * g(m) <= 0:
                    b = m
                else:
                    a = m
            sols.append((a + b) / 2)
        prev = (L2, gv)

    out = []
    for L2 in sols:
        W = f * (1 + L2 / r ** 2)
        X = math.sqrt(W)
        Wpp = fpp + L2 * (fpp / r ** 2 - 4 * fp / r ** 3 + 6 * f / r ** 4)
        Upp = 2 * eps ** 2 * q * q / r ** 4 - 4 * eps * q * X / r ** 3 - Wpp
        lam2 = Upp / (2 * (X / f) ** 2)
        out.append((L2, lam2))
    return out


def charged_scan(q, eps, r_max_offset=2.0, step=0.01):
    """Scan r from just outside the photon sphere; return (count of unstable
    circular orbits found, max lambda^2/lambda_ph^2, radius of the max)."""
    rph = float(r_photon(q))
    lph = float(lambda_ph2(q))
    count = 0
    best = (0.0, None)
    k = 1
    while k * step <= r_max_offset:
        r = rph + k * step
        for _L2, lam2 in charged_circular(q, eps, r):
            if lam2 > 0:
                count += 1
                if lam2 / lph > best[0]:
                    best = (lam2 / lph, r)
        k += 1
    return count, best[0], best[1]
