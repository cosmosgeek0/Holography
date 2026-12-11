"""Reconstruction of SCHEDULED G64-local (64.7)-(64.8).
Contact: admin@cosmosgeek.org, b321014@iiit-bh.ac.in
ChatGPT assisted with the reconstruction and checks. See README.md.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise SystemExit("Run without -O so all checks are active.")

# Each row stores (x, coefficient of sqrt(k) in y, k, t) for one unit ray.
h = F(1, 2)
rays = [(h, h, 3, 0), (h, -h, 3, 0), (-h, h, 7, 1), (-h, -h, 7, -1)]
unequal = (1, F(1, 4), F(1, 4), 1)
control = (1, 1, 1, 1)


def reduced(radii):
    """Accumulate (g - (gU)(gU)^T)/r, then eliminate the time coordinate."""
    xx = yy = xt = tt = yt7 = F(0)
    xy = {3: F(0), 7: F(0)}
    for (x, c, k, t), r in zip(rays, radii):
        assert x*x + k*c*c - t*t == 1 and r > 0
        xx += (1 - x*x)/r
        yy += (1 - k*c*c)/r
        xy[k] -= x*c/r
        xt += x*t/r
        tt -= F(1 + t*t)/r
        if t:
            assert k == 7
            yt7 += c*t/r
    assert tt < 0
    # Return Sxx, Syy and coefficients of sqrt(3), sqrt(7) in Sxy.
    return xx-xt*xt/tt, yy-7*yt7*yt7/tt, xy[3], xy[7]-xt*yt7/tt


def peak(radii, e):
    """Independently maximize the actual four lengths at (e, -2e, t)."""
    def dec(q):
        return D(q.numerator)/q.denominator

    gates = [(dec(r)*dec(x), dec(r)*dec(c)*D(k).sqrt(), dec(r)*t)
             for (x, c, k, t), r in zip(rays, radii)]

    def evaluate(t):
        value = slope = D(0)
        for X, Y, T in gates:
            q = (X-e)**2 + (Y+2*e)**2 - (T-t)**2
            assert q > 0
            length = q.sqrt()
            value += length
            slope += (T-t)/length
        return value, slope

    lo, hi = D("-0.01"), D("0.01")
    assert evaluate(lo)[1] > 0 > evaluate(hi)[1]
    for _ in range(130):
        mid = (lo + hi)/2
        if evaluate(mid)[1] > 0:
            lo = mid
        else:
            hi = mid
    return evaluate((lo + hi)/2)[0]


def main():
    assert sum(x for x, c, k, t in rays) == sum(t for x, c, k, t in rays) == 0
    assert all(sum(c for x, c, k, t in rays if k == m) == 0 for m in (3, 7))
    # g(U,V)<1 iff c*C*sqrt(k*K) < gap. Square only after resolving signs.
    for (x, c, k, t), (X, C, K, T) in combinations(rays, 2):
        gap = 1 - x*X + t*T
        square = (c*C)**2 * k*K
        if c*C > 0:
            assert gap > 0 and square < gap**2
        else:
            assert gap >= 0 or square > gap**2
    assert reduced(control) == (3, F(1, 6), 0, 0)
    xx, yy, a, b = reduced(unequal)
    assert (xx, yy, a, b) == (F(153, 20), F(5, 12), F(3, 4), h)
    # v=(1,-2). Certify v^T S v < 0 using rational lower bounds on the roots.
    assert (xx + 4*yy, -4*a, -4*b) == (F(559, 60), -3, -2)
    assert F(5, 3)**2 < 3 and F(5, 2)**2 < 7
    assert xx + 4*yy - 4*(a*F(5, 3) + b*F(5, 2)) == -F(41, 60) < 0
    print("Exact checks passed.")
    with localcontext() as ctx:
        ctx.prec = 50
        e = D("1e-5")
        target = D(559)/60 - 3*D(3).sqrt() - 2*D(7).sqrt()
        for name, radii, limit in (("equal", control, D(11)/3),
                                   ("unequal", unequal, target)):
            left, zero, right = (peak(radii, s) for s in (-e, D(0), e))
            assert abs(zero - (D(4) if radii == control else D("2.5"))) < D("1e-40")
            assert (left-zero)*limit > 0 and (right-zero)*limit > 0
            numerical = (left - 2*zero + right)/(e*e)
            assert abs(numerical - limit) < D("1e-8")
            print(f"{name:7}  analytic {limit:+.12f}  centered {numerical:+.12f}")


if __name__ == "__main__":
    main()
