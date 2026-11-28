"""Certified Shannon gap by integrated power series, using pure Python 3."""
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from math import factorial, comb


def radical_free_weights(order):
    # g_m = ((a c_+)^m - (a c_-)^m) / sqrt(5).
    g = [F(0), F(1,25)]
    for _ in range(2, order+1):
        g.append(g[-1]/5 - g[-2]/125)
    weights = []
    for m in range(order+1):
        odd = F(4,25)*F(4,125)**((m-1)//2) if m%2 else 0
        weights.append(odd+4*(-1)**m*g[m])
    assert min(weights) == 0 and weights[:2] == [0,0]
    return weights


def convolve(left, right):
    return [sum(left[i]*right[j-i] for i in range(j+1)) for j in range(len(left))]


def partial_sum(weights, direction):
    order = len(weights)-1
    fac = [factorial(i) for i in range(order+1)]
    with localcontext() as ctx:
        ctx.prec = 48
        ctx.rounding = direction
        weights = [D(t.numerator)/D(t.denominator) for t in weights]
        total = D(0)
        for k in range(2,order+1):
            h = [D(1)/D(fac[i]*(k-1-i)*(k-i)) for i in range(k-1)]
            h3 = convolve(h, convolve(h,h))
            total += sum(weights[k-n]*D(comb(k,n)*fac[n])*h3[n]/D(5**n)
                         for n in range(k-1))
        root = D(5).sqrt()
        root = root.next_minus() if direction == ROUND_FLOOR else root.next_plus()
        return total*root*5/7


def main(order=218):
    weights = radical_free_weights(order)
    low = partial_sum(weights, ROUND_FLOOR)
    high = partial_sum(weights, ROUND_CEILING)
    r = F(39,50)
    ratio = r*F(order+2,order)
    assert ratio < 1
    tail = F(5,7)*F(10,8)*F(4,125)*comb(order+1,2)*r**(order-1)/(1-ratio)
    with localcontext() as ctx:
        ctx.prec = 46
        ctx.rounding = ROUND_CEILING
        tail_upper = D(tail.numerator)/D(tail.denominator)
        upper = high+tail_upper
        log_cube_upper = D(2).ln().next_plus()**3
        ctx.rounding = ROUND_FLOOR
        lower = low-tail_upper
        bits_lower = lower/log_cube_upper
        log_cube_lower = D(2).ln().next_minus()**3
        ctx.rounding = ROUND_CEILING
        bits_upper = upper/log_cube_lower
    print("tail bound", tail_upper)
    print("nats^3", lower, upper)
    print("bits^3", bits_lower, bits_upper)
    if not (D("0.0080858888596141015350") < lower <= upper
            < D("0.0080858888596141015597")):
        raise ArithmeticError("The interval failed to certify the published bounds")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with standard Python; these checks require assertions enabled.")
    main()
