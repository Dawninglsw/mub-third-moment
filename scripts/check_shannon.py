"""Haar third central moment of the Shannon entropy sum, ABC minus ABE (nats^3).
Run with Python 3. Uses a bounded positive integral and deterministic quadrature.
"""
from math import comb, cos, fsum, gamma, isfinite, pi, sin, sqrt

ROOT5 = sqrt(5.0)
C1 = (ROOT5 - 1) / 4
C2 = (ROOT5 + 1) / 4


def legendre(order):
    """Gauss-Legendre nodes and weights on [0,1], in symmetric pairs."""
    nodes = []
    for i in range(1, order // 2 + 1):
        z = cos(pi * (i - 0.25) / (order + 0.5))
        for _ in range(16):
            previous, current = 1.0, z
            for degree in range(2, order + 1):
                previous, current = current, ((2 * degree - 1) * z * current
                                              - (degree - 1) * previous) / degree
            derivative = order * (previous - z * current) / (1 - z*z)
            shift = current / derivative
            if abs(shift) < 2e-16:
                break
            z -= shift
        else:
            raise ArithmeticError("Gauss-Legendre root did not converge")
        weight = 1 / ((1 - z*z) * derivative**2)
        nodes.extend([((1 - z) / 2, weight), ((1 + z) / 2, weight)])
    if order % 2 or abs(fsum(w for _, w in nodes) - 1) > 8e-14:
        raise ArithmeticError("Quadrature requires a normalized even-order rule")
    return sorted(nodes)


def kernel(x, y, z):
    f = 1 - (x*y + y*z + z*x) / 5
    ell = 2*x*y*z / (5*ROOT5)
    numerator = ROOT5 * f / 2 + 5*ell / 4
    return (8/175) * numerator / ((f*f - ell*ell) * (f + C1*ell) * (f + C2*ell))


def integral(order):
    nodes = [(x, w*(1-x)) for x, w in legendre(order)]
    return fsum(wx*wy*fsum(wz*kernel(x, y, z) for z, wz in nodes)
                for x, wx in nodes for y, wy in nodes)


def half_order_transform(order):
    """ABC minus ABE for E exp[(sum of half-order Renyi entropies)/2]."""
    # At alpha=1/2 the three coordinate weights become sqrt(x*(1-x)).
    # Second-kind Gauss-Chebyshev on [0,1] includes the full weight.
    nodes = []
    for j in range(1, order + 1):
        angle = j*pi/(order + 1)
        nodes.append(((1 + cos(angle))/2, pi*sin(angle)**2/(4*(order+1))))
    weighted = fsum(wx*wy*fsum(wz*kernel(x, y, z) for z, wz in nodes)
                    for x, wx in nodes for y, wy in nodes)
    alpha = 0.5
    radial_moment = gamma(5 + 3*alpha)/gamma(5)
    tsallis_gap = 210*(alpha/gamma(2-alpha))**3*weighted/radial_moment
    return (1-alpha)**3*tsallis_gap/6


def discretization_bound(order):
    # Expand the four reciprocal factors (1-v)^(-1) together by total order.
    # Each v is in [0, 0.78], with degree <=1 in each coordinate. Including
    # the numerator gives coordinate degree <=k+2, hence k<=2n-3 is exact.
    # Both the integral and its positive normalized quadrature have tail
    # <=0.1 sum_{k>=2n-2} binom(k+3,3) 0.78^k. This excludes roundoff.
    k = 2*order - 2
    r = 0.78
    ratio = r*(k+4)/(k+1)
    return 0.2*comb(k+3, 3)*r**k / (1-ratio)


def main():
    expected = 0.0080858888596141
    for order in (12, 32, 96):
        value = integral(order)
        if not isfinite(value) or abs(value - expected) > 2e-13:
            raise ArithmeticError(f"Unexpected Shannon gap {value!r} at order {order}")
        print(f"n={order}: {value:.16f} nats^3")
    bound = discretization_bound(96)
    print(f"Order-96 analytic quadrature error bound (before roundoff): {bound:.3g}")
    if not (0 < bound < 1e-12):
        raise ArithmeticError("Unexpected truncation bound")
    for order in (16, 32):
        value = half_order_transform(order)
        if not isfinite(value) or abs(value-0.000359372799151447) > 2e-14:
            raise ArithmeticError("Unexpected half-order Renyi transform gap")
        print(f"Half-order Renyi transform, n={order}: {value:.16f}")


if __name__ == "__main__":
    main()
