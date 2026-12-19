"""Exact arithmetic checks for the critical stability estimate.

This verifies the numerical inequalities, plus two quadratic identities
by polarization. The analytic and geometric arguments are in PROOF.md.
"""

from fractions import Fraction as Q
from itertools import combinations_with_replacement


def check(test, label):
    if not test:
        raise AssertionError(label)


def enclosures():
    # Machin's identity, with the alternating series error bound.
    def atan_bounds(x):
        small = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(8))
        return small, small + x**17 / 17

    a, b = atan_bounds(Q(1, 5))
    c, d = atan_bounds(Q(1, 239))
    pi_lo, pi_hi = Q("3.1415"), Q("3.1416")
    check(pi_lo < 16*a-4*d < 16*b-4*c < pi_hi, "pi enclosure")
    # log 2 = 2 atanh(1/3), with the tail bounded geometrically.
    x = Q(1, 3)
    lower = 2 * sum(x**(2*j+1) / (2*j+1) for j in range(8))
    upper = lower + 2*x**17 / (17*(1-x*x))
    log_lo, log_hi = Q("0.6931"), Q("0.6932")
    check(log_lo < lower < upper < log_hi, "log enclosure")
    return pi_lo/2, pi_hi/2, log_lo, log_hi


def quadratic_identities():
    # At a fixed r, let h=r f_r, j=r g_r. Use (5) to eliminate
    # time derivatives. The two residual polynomials are homogeneous
    # quadratic, so testing e_i+e_j for i<=j suffices identically.
    for i, j in combinations_with_replacement(range(4), 2):
        coeff = [0]*4
        coeff[i] += 1
        coeff[j] += 1
        f, g, h, m = coeff
        ft, gt = -m - 2*g, h
        original = ft*ft + h*h + gt*gt + m*m + 2*g*g
        derivative = f*f + g*g + 2*(f*h + g*m)
        check(original == 2*(ft*ft + (f+h)**2)-2*derivative, "radial energy (6)")
        H, dH, J, dJ = coeff
        boundary_derivative = 2*(dH*J+H*dJ)-2*H*dH
        residual = (dH-J)**2-J**2-dJ**2
        check((H-dH)**2-(H-dJ)**2 == residual + boundary_derivative,
              "angular integration by parts after (8)")


def constants():
    lo, hi, log_lo, log_hi = enclosures()
    # L = pi/2, k = 2/(L+1/L).
    k_lo = 2/(hi + 1/lo)
    k_hi = 2/(lo + 1/hi)
    check(Q("0.9") < k_lo < k_hi < 1, "critical range")
    alpha = Q(1, 137)
    delta = Q("0.015")
    ext = Q("1.04")
    check(2*alpha < delta, "inner smearing")
    check(16*k_hi/15 + 8*alpha < ext, "outer smearing")
    # Cube the lower bound on the exterior kinetic coefficient.
    check(Q(15, 4)**3 * (4*lo)**2 * Q(2, 5)**8 > 1, "obstacle energy")
    check(Q(27, 256)*8*hi*ext**4 < Q("1.6"), "exterior integral (3)")
    check((k_hi+delta)**2 < 2, "angular complement")
    check(2-k_hi*hi/3 > Q("1.5"), "bulk coefficient (9)")
    check(hi/2-1/hi < Q("0.15"), "squared norm of T derivative")
    check(Q("1.5")*(1+hi**2) < Q("5.25"), "weighted H coefficient")
    check(3*hi**2*Q("0.15") < Q("1.125"), "weighted v coefficient")
    check(delta*Q("5.25")*2 < Q("0.16"), "H trace in (10)")
    check(delta*(4*Q("5.25")+3)*hi/2 < Q("0.29"), "X in (10)")
    check(delta*Q("1.125") < Q("0.02"), "Y in (10)")
    check(Q(6, 5) + Q("0.29") < Q("1.5"), "X absorption")
    check(1 + Q(5, 6) + Q("0.02") < 2, "Y absorption")
    # Monotone upper bounds on the angular double integrals.
    mixed = Q(2, 3)*(1-log_lo)
    u_bound = (2*hi**2*log_hi-hi + mixed) / lo
    # 2 A^2 log_hi - A is increasing for A >= 1.
    check(4*log_hi > 1, "monotonicity")
    g_bound = (2*log_hi-1 + mixed) / lo
    check(0 < lo-hi**3/3 <= hi-lo**3/3 < Q("0.28"), "norm of g")
    check(u_bound/(lo**3/3) < Q("1.1"), "first projection")
    check(g_bound/(lo-hi**3/3) < Q("1.4"), "second projection")
    check(2*log_hi/lo < Q("0.9"), "H moment")
    check(2*log_hi/lo/4 < Q("0.225"), "T moment")
    check(2*Q("0.225")+2*Q("1.4")*Q("0.28")/lo**2 < Q("0.8"), "J moment")
    check(2*(Q("1.1")+Q("1.4")) + Q("0.8") + Q("0.16")*Q("0.9") < 7,
          "total angular cost (11)")
    margin = Q("0.9")**2 / (8*alpha) - Q(5, 4)*(7 + Q("1.6"))
    check(margin > 0, "final lower bound")
    print("Certified positive coefficient exceeds", margin)


if __name__ == "__main__":
    quadratic_identities()
    constants()
    print("All exact arithmetic checks passed.")
