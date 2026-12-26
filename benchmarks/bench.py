"""Benchmark tables for photonbound-lab.  Run: python3 -m benchmarks.bench"""

from decimal import Decimal as D
from fractions import Fraction

from photonbound.core import (
    census, charged_scan, entropy_bound, isco_radius, kappa,
    kappa_crossing_q, kappa_violating_interval, lambda2_neutral,
    lambda_ph2, lambda_ph2_max, r_horizon, r_photon,
)


def table1_landmarks():
    print("== 1. Landmarks vs q (M=1) ==")
    print(f"{'q':>5} {'r_+':>8} {'r_ph':>8} {'r_ISCO':>8} {'lam_ph^2':>10} "
          f"{'kappa^2':>10} {'4/(27r_+^2)':>12} {'lam_ph/ent':>10}")
    for qs in ["0", "0.2", "0.5", "0.8", "0.9", "0.99", "1"]:
        q = D(qs)
        print(f"{qs:>5} {float(r_horizon(q)):8.4f} {float(r_photon(q)):8.4f} "
              f"{float(isco_radius(q)):8.4f} {float(lambda_ph2(q)):10.6f} "
              f"{float(kappa(q)) ** 2:10.6f} {float(entropy_bound(q)):12.6f} "
              f"{float(lambda_ph2(q) / entropy_bound(q)):10.4f}")


def table2_census():
    print("\n== 2. Exact census, rational q in {0,1/10,...,1}, r step 1/20 ==")
    res = census([Fraction(i, 10) for i in range(11)])
    print(res)


def table3_branch_profile():
    print("\n== 3. lambda^2/lambda_ph^2 along the unstable branch ==")
    print("t = (r - r_ph)/(r_ISCO - r_ph)")
    for qs in ["0", "0.5", "0.9", "1"]:
        q = D(qs)
        rph, risco, lph = r_photon(q), isco_radius(q), lambda_ph2(q)
        row = []
        for ts in ["0.01", "0.1", "0.25", "0.5", "0.75", "0.9"]:
            r = rph + D(ts) * (risco - rph)
            lam = (6 * r * r - r ** 3 - 9 * q * q * r + 4 * q ** 4) / r ** 6
            row.append(f"t={ts}:{float(lam / lph):.4f}")
        print(f"q={qs:>4} " + "  ".join(row))


def table4_sharpness():
    print("\n== 4. Sharpness: r -> r_ph+ (neutral, ultrarelativistic limit) ==")
    for qs in ["0", "0.5", "1"]:
        q = D(qs)
        rph, lph = r_photon(q), lambda_ph2(q)
        row = []
        for ds in ["0.1", "0.01", "0.001", "0.0001"]:
            r = rph + D(ds)
            lam = (6 * r * r - r ** 3 - 9 * q * q * r + 4 * q ** 4) / r ** 6
            row.append(f"d={ds}:ratio={float(lam / lph):.6f}")
        print(f"q={qs:>4} " + "  ".join(row))
    # Schwarzschild deficit scaling: ratio = 1 - (5/3) d + O(d^2)
    print("Schwarzschild (1-ratio)/d -> 5/3 = 1.666667:")
    for ds in ["0.01", "0.001", "0.0001"]:
        r = D(3) + D(ds)
        lam = (6 * r * r - r ** 3) / r ** 6
        print(f"  d={ds}: {float((1 - lam * 27) / D(ds)):.6f}")


def table5_kappa():
    print("\n== 5. kappa is not a universal bound ==")
    qstar = kappa_crossing_q()
    print(f"lambda_ph = kappa at q* = {float(qstar):.10f}")
    for qs in ["0.9", "0.95", "0.99", "1"]:
        iv = kappa_violating_interval(qs)
        if iv is None:
            print(f"q={qs}: no lambda > kappa orbit")
        else:
            print(f"q={qs}: lambda > kappa for r in ({float(iv[0]):.4f}, "
                  f"{float(iv[1]):.4f}), width {float(iv[1] - iv[0]):.4f}")


def table6_entropy():
    print("\n== 6. Entropy bound slack ==")
    for qs in ["0", "0.1", "0.3", "0.5", "0.7", "0.9", "1"]:
        q = D(qs)
        print(f"q={qs:>4} lambda_ph^2/entropy_bound = "
              f"{float(lambda_ph2(q) / entropy_bound(q)):.6f}")


def table7_lambda_ph_max():
    print("\n== 7. lambda_ph^2 is not monotone in q ==")
    q, val = lambda_ph2_max()
    print(f"max at q = {float(q):.6f}, lambda_ph^2 = {float(val):.8f}, "
          f"vs Schwarzschild 1/27 = {1/27:.8f} "
          f"(+{float(val * 27 - 1) * 100:.2f}%), extremal 1/32 = {1/32:.8f}")


def table8_exact_special():
    print("\n== 8. Exact special cases (Fraction) ==")
    print("q=0: lambda^2(r) = (6-r)/r^4; r=3 ->", lambda2_neutral(3, 0),
          " r=4 ->", lambda2_neutral(4, 0), " r=6 ->", lambda2_neutral(6, 0))
    print("q=1: lambda^2(r) = -(r-1)^2 (r-4)/r^6; r=2 ->",
          lambda2_neutral(2, 1), " r=3 ->", lambda2_neutral(3, 1),
          " r=4 ->", lambda2_neutral(4, 1))
    print("q=1/2, r=3 ->", lambda2_neutral(3, Fraction(1, 2)))


def table9_charged():
    print("\n== 9. Charged particles: max lambda^2/lambda_ph^2 on scan ==")
    print("r from r_ph+0.01 to r_ph+2 step 0.01; eps = specific charge")
    for q in [0.5, 0.9, 1.0]:
        for eps in [-2, -1, -0.5, -0.1, 0.1, 0.5, 1, 2]:
            count, best, rbest = charged_scan(q, eps)
            print(f"q={q} eps={eps:>5}: unstable orbits {count:>3}, "
                  f"max ratio {best:.6f} at r={rbest}")


def table10_charged_approach():
    print("\n== 10. Charged approach to the bound as r -> r_ph+ (q=0.9) ==")
    from photonbound.core import charged_circular
    q = 0.9
    rph = float(r_photon(q))
    lph = float(lambda_ph2(q))
    for eps in [-1, -0.1, 0.1, 0.5]:
        row = []
        for d in [0.1, 0.01, 0.001]:
            sols = [(L2, l2) for L2, l2 in charged_circular(q, eps, rph + d)
                    if l2 > 0]
            row.append(f"d={d}:ratio={max(l2 for _L, l2 in sols) / lph:.6f}"
                       if sols else f"d={d}:none")
        print(f"eps={eps:>5} " + "  ".join(row))


if __name__ == "__main__":
    table1_landmarks()
    table2_census()
    table3_branch_profile()
    table4_sharpness()
    table5_kappa()
    table6_entropy()
    table7_lambda_ph_max()
    table8_exact_special()
    table9_charged()
    table10_charged_approach()
