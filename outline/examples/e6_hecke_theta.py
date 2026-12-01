"""Reproduce the Gaussian lattice example in section I.4.1 of zeta-paper_v2.

Run with Python 3.8 or later. The lattice sums use floating point. The
normalized derivatives r_k are also computed independently over the rationals.
"""

from fractions import Fraction
from math import comb, exp, fsum, gamma, lgamma, log, pi


def lattice_moment(n):
    """Real part of T_n on the square |a|, |b| <= 12 (the imaginary parts cancel)."""
    # The omitted shell max(|a|, |b|) = m has absolute contribution at most
    # 8m (sqrt(2) m)^n exp(-pi m^2). For 0 <= n <= 120 and m >= 13 the
    # bound decreases by at least a factor of two per shell.
    return fsum(
        ((a + b * 1j) ** n).real * exp(-pi * (a * a + b * b))
        for a in range(-12, 13)
        for b in range(-12, 13)
    )


def normalized_derivatives(max_k):
    """Return r_0 through r_max_k via the differential equations in Le4 and Le8."""
    # Write S = sl^flat, Q = S^2 / 2 and F = exp(E_1). Then S'' = Q S,
    # E_1'' = -Q and F' = E_1' F. Store the nonzero derivative orders at 0:
    # S^(4k+1), Q^(4k+2), F^(4k), respectively. Products use Leibniz's rule.
    sine = [1]
    half_square = []
    exponential = [1]
    for k in range(max_k):
        square = sum(
            comb(4 * k + 2, 4 * j + 1) * sine[j] * sine[k - j]
            for j in range(k + 1)
        )
        half_square.append(square // 2)  # Le3: S(0) = 0, so S^2 / 2 is integral.
        sine.append(sum(
            comb(4 * k + 3, 4 * j + 2) * half_square[j] * sine[k - j]
            for j in range(k + 1)
        ))
        exponential.append(-sum(
            comb(4 * k + 3, 4 * j + 3) * half_square[j] * exponential[k - j]
            for j in range(k + 1)
        ))
    return [Fraction((-1) ** k * e, 4 ** k) for k, e in enumerate(exponential)]


def main():
    # Substituting t^4 in the defining period integral gives B(1/4, 1/2)/2.
    period = gamma(0.25) * gamma(0.5) / (2 * gamma(0.75))
    t0 = lattice_moment(0)
    print(f"varpi = {period:.10f}")
    print(f"T_0 = {t0:.10f}")
    print(f"T_4 / T_0 = {lattice_moment(4) / t0:.10f}")
    exact = normalized_derivatives(30)
    print(" k   r_k (exact)   r_k (lattice sum)")
    for k in range(1, 6):
        estimate = lattice_moment(4 * k) / (t0 * (period / pi) ** (4 * k))
        print(f"{k:2}   {str(exact[k]):>12}   {estimate:.10f}")

    n = 120
    print(f"log |T_120| = {log(abs(lattice_moment(n))):.1f}")
    print(f"(log(120!) - 120 log(pi)) / 2 = {(lgamma(n + 1) - n * log(pi)) / 2:.1f}")
    print(f"log(120!) = {lgamma(n + 1):.1f}")
    numerator = abs(exact[30].numerator)  # The denominator is a power of 2 (Le8).
    exponent = 0
    while numerator and numerator % 3 == 0:
        numerator //= 3
        exponent += 1
    print(f"v_3(r_30) = {exponent}")


if __name__ == "__main__":
    main()
