import unittest
from decimal import Decimal as D
from fractions import Fraction

from photonbound.core import (
    census, charged_circular, entropy_bound, isco_polynomial, isco_radius,
    kappa, kappa_crossing_q, kappa_violating_interval, lambda2_neutral,
    lambda2_neutral_deriv, lambda2_oracle, lambda_ph2, lambda_ph2_max,
    r_horizon, r_photon,
)


class TestExactFormula(unittest.TestCase):
    def test_oracle_agrees_on_grid(self):
        for qi in range(0, 11):
            q = Fraction(qi, 10)
            for ri in range(32, 140, 3):
                r = Fraction(ri, 20)
                if r * r - 3 * r + 2 * q * q <= 0:
                    continue
                self.assertEqual(lambda2_neutral(r, q), lambda2_oracle(r, q))

    def test_schwarzschild_values(self):
        self.assertEqual(lambda2_neutral(3, 0), Fraction(1, 27))
        self.assertEqual(lambda2_neutral(4, 0), Fraction(1, 128))
        self.assertEqual(lambda2_neutral(6, 0), 0)

    def test_extremal_factorisation(self):
        for ri in range(41, 120):
            r = Fraction(ri, 20)
            self.assertEqual(lambda2_neutral(r, 1),
                             -(r - 1) ** 2 * (r - 4) / r ** 6)
        self.assertEqual(lambda2_neutral(2, 1), Fraction(1, 32))

    def test_derivative_matches_finite_difference_exactly(self):
        # derivative of a rational function: check against symbolic values
        # at rational points via the quotient-rule oracle in Fraction
        for q in [Fraction(0), Fraction(1, 2), Fraction(1)]:
            for r in [Fraction(7, 2), Fraction(4), Fraction(5)]:
                h = Fraction(1, 10 ** 6)
                fd = (lambda2_neutral(r + h, q)
                      - lambda2_neutral(r - h, q)) / (2 * h)
                exact = lambda2_neutral_deriv(r, q)
                self.assertLess(abs(float(fd - exact)), 1e-9)

    def test_isco_polynomial_sign(self):
        # lambda^2 > 0 exactly where the ISCO polynomial is negative
        for qi in range(11):
            q = Fraction(qi, 10)
            for ri in range(31, 160):
                r = Fraction(ri, 20)
                if isco_polynomial(r, q) == 0:
                    continue
                self.assertEqual(lambda2_neutral(r, q) > 0,
                                 isco_polynomial(r, q) < 0)


class TestLandmarks(unittest.TestCase):
    def test_schwarzschild_landmarks(self):
        self.assertEqual(r_photon(0), D(3))
        self.assertEqual(r_horizon(0), D(2))
        self.assertLess(abs(lambda_ph2(0) - D(1) / D(27)), D("1e-45"))
        self.assertEqual(kappa(0), D("0.25"))
        self.assertLess(abs(entropy_bound(0) - D(1) / D(27)), D("1e-45"))
        self.assertLess(abs(isco_radius(0) - 6), D("1e-30"))

    def test_extremal_landmarks(self):
        self.assertEqual(r_photon(1), D(2))
        self.assertEqual(r_horizon(1), D(1))
        self.assertEqual(lambda_ph2(1), D(1) / D(32))
        self.assertEqual(kappa(1), D(0))
        self.assertLess(abs(entropy_bound(1) - D(4) / D(27)), D("1e-45"))
        self.assertLess(abs(isco_radius(1) - 4), D("1e-30"))

    def test_photon_sphere_relation(self):
        for qs in ["0.1", "0.5", "0.9", "0.99"]:
            q = D(qs)
            r = r_photon(q)
            self.assertLess(abs(r * r - 3 * r + 2 * q * q), D("1e-45"))

    def test_lambda_ph_below_entropy_bound_except_schwarzschild(self):
        for qi in range(1, 21):
            q = D(qi) / D(20)
            self.assertLess(lambda_ph2(q), entropy_bound(q))

    def test_entropy_ratio_decreasing(self):
        ratios = [lambda_ph2(D(i) / D(20)) / entropy_bound(D(i) / D(20))
                  for i in range(21)]
        for a, b in zip(ratios, ratios[1:]):
            self.assertGreater(a, b)

    def test_lambda_ph_max_interior(self):
        q, val = lambda_ph2_max()
        self.assertGreater(q, D("0.7"))
        self.assertLess(q, D("0.9"))
        self.assertGreater(val, D(1) / D(27))
        self.assertGreater(val, lambda_ph2(1))

    def test_kappa_crossing(self):
        qstar = kappa_crossing_q()
        self.assertGreater(qstar, D("0.94"))
        self.assertLess(qstar, D("0.95"))
        self.assertLess(abs(lambda_ph2(qstar) - kappa(qstar) ** 2),
                        D("1e-40"))
        self.assertIsNone(kappa_violating_interval("0.9"))
        iv = kappa_violating_interval("0.99")
        self.assertIsNotNone(iv)
        self.assertGreater(iv[1], iv[0])


class TestCensus(unittest.TestCase):
    def test_census_no_violations(self):
        res = census([Fraction(i, 10) for i in range(11)])
        self.assertGreater(res["points"], 300)
        self.assertEqual(res["bound_violations"], 0)
        self.assertEqual(res["entropy_violations"], 0)
        # lambda^2 strictly decreasing along the whole unstable branch,
        # for every q in the census (stronger than the Schwarzschild
        # monotonicity stated in the abstract)
        self.assertEqual(res["deriv_nonnegative"], 0)
        self.assertLess(res["max_ratio"], 1)
        self.assertGreater(res["max_ratio"], D("0.9"))


class TestCharged(unittest.TestCase):
    def test_neutral_limit_matches_exact(self):
        for q, r in [(0.5, 3.0), (0.9, 2.6), (1.0, 2.5)]:
            sols = charged_circular(q, 0.0, r)
            self.assertEqual(len(sols), 1)
            exact = float(lambda2_neutral(Fraction(str(r)), Fraction(str(q))))
            self.assertAlmostEqual(sols[0][1], exact, places=12)

    def test_small_charge_continuity(self):
        base = charged_circular(0.5, 0.0, 3.0)[0][1]
        near = charged_circular(0.5, 0.001, 3.0)[0][1]
        self.assertLess(abs(near - base), 1e-4)

    def test_opposite_sign_closer_to_bound(self):
        # at fixed r just outside the photon sphere, opposite-sign charge
        # raises lambda^2 toward lambda_ph^2, same-sign lowers it
        q, r = 0.9, float(r_photon("0.9")) + 0.05
        vals = {}
        for eps in [-1, -0.1, 0.1, 0.5]:
            sols = [l2 for _L, l2 in charged_circular(q, eps, r) if l2 > 0]
            self.assertEqual(len(sols), 1)
            vals[eps] = sols[0]
        self.assertGreater(vals[-1], vals[-0.1])
        self.assertGreater(vals[-0.1], vals[0.1])
        self.assertGreater(vals[0.1], vals[0.5])
        self.assertLess(vals[-1], float(lambda_ph2(q)))

    def test_same_sign_limit_below_bound_opposite_sign_sharp(self):
        # r -> r_ph+: opposite-sign charge still approaches lambda_ph^2,
        # same-sign charge saturates strictly below it (finite L at the
        # photon sphere because repulsion supplies part of the support)
        q = 0.9
        rph = float(r_photon(q))
        lph = float(lambda_ph2(q))
        opp = [l2 for _L, l2 in charged_circular(q, -0.5, rph + 1e-4)
               if l2 > 0]
        same = [l2 for _L, l2 in charged_circular(q, 0.5, rph + 1e-4)
                if l2 > 0]
        self.assertEqual(len(opp), 1)
        self.assertEqual(len(same), 1)
        self.assertGreater(opp[0] / lph, 0.9999)
        self.assertLess(same[0] / lph, 0.85)
        self.assertGreater(same[0] / lph, 0.83)

    def test_extremal_same_sign_unit_charge_no_unstable_orbit(self):
        rph = float(r_photon(1))
        for k in range(1, 200):
            r = rph + k * 0.01
            sols = [l2 for _L, l2 in charged_circular(1.0, 1.0, r) if l2 > 0]
            self.assertEqual(sols, [])

    def test_charged_never_exceeds_bound_on_scan(self):
        from photonbound.core import charged_scan
        for q in [0.5, 0.9, 1.0]:
            for eps in [-2, -0.5]:
                _count, best, _r = charged_scan(q, eps)
                self.assertLess(best, 1.0)
                self.assertGreater(best, 0.99)
            # same-sign charge approaches the bound much more slowly:
            # at the scan edge r_ph + 0.01 it is still well below it
            _count, best, _r = charged_scan(q, 0.5)
            self.assertLess(best, 1.0)
            self.assertGreater(best, 0.6)
            self.assertLess(best, 0.96)


if __name__ == "__main__":
    unittest.main()
