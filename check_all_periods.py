"""Exact checks for Sections 6.3 and 6.4. Python 3.9+, standard library.

Polynomials in t are stored from the constant term up. All comparisons are
rational. The finite witness loop includes all pairs and uses no rounding.
"""
from fractions import Fraction as F
from itertools import combinations


def require(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


class Poly:
    """Small exact polynomial ring for checking identities coefficient by coefficient."""

    def __init__(self, *terms):
        a = list(map(F, terms))
        while a and not a[-1]:
            a.pop()
        self.a = tuple(a)

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __call__(self, x):
        y = 0
        for c in reversed(self.a):
            y = y*x + c
        return y

    def derivative(self):
        return Poly(*(i*c for i, c in enumerate(self.a) if i))

    def __add__(self, other):
        b = self.cast(other).a
        a = list(self.a) + [0]*max(0, len(b)-len(self.a))
        for i, v in enumerate(b):
            a[i] += v
        return Poly(*a)

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-v for v in self.a))

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, other):
        b = self.cast(other).a
        a = [0]*(len(self.a)+len(b))
        for i, u in enumerate(self.a):
            for j, v in enumerate(b):
                a[i+j] += u*v
        return Poly(*a)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * F(1, scalar)

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "polynomial exponent")
        p = Poly(1)
        for _ in range(n):
            p = p*self
        return p


def H(t):
    u = t*(1-t)
    return 6 + 8*u + 2*u**2


def verify_quartic():
    t = Poly(0, 1)
    u = t*(1-t)
    h, e, c = H(t), 2*u**2, 1-6*t**2+4*t**3
    e2, c2 = e(2*t), c(2*t)
    det = 1 - h*e2 + e2**2 - c2**2
    require(not (1-h*e+e**2-c**2).a, "first harmonic kernel")
    require(not (det - 16*t**3*(1-2*t)**2*(1-3*t)*(4+3*t-5*t**2)).a,
            "second harmonic determinant")

    f = t**2/180 - t**4/144 + t**5/240 - t**6/1440
    g = f(2*t)/64
    o = f-g
    require(f(1)/2 == F(1, 960), "odd sixth-power sum")
    require(not (f.derivative().derivative() -
                 (F(1, 90) - t**2/12 + t**3/12 - t**4/48)).a, "cosine sum")

    def J(poly):
        return 2*poly - poly(2*t)/2

    A = g.derivative()(2*t) - 2*g.derivative()
    C, D = o.derivative()(2*t), o.derivative()
    T = 2 - e*h - 2*c
    q = T**2/960 + 4*c*T*o + 4*c**2*J(o) - 2*(h*(1+e**2)-4*e)*J(g)
    p, r = A+e*C, -e*A-C+2*c*D
    adj = (p**2*(h**2-2) + 2*p*r*h + 2*r**2
           - e2*((p**2+r**2)*h + 4*p*r) + 2*c2*(p**2+p*r*h+r**2))
    P = 1 + 3*t + 16*t**2 + 4*t**3 - 40*t**4 + 12*t**5 + 14*t**6 - 6*t**7
    lhs = 15*q*det/8 - 144*adj
    rhs = -t**8*(2+u)**2*(1-t)**3*(1-2*t)**4*P/4
    require(not (lhs-rhs).a and lhs.a, "quartic numerator")
    # Positivity of P follows by grouping 16t^2-40t^4 and 14t^6-6t^7.
    require(16 - 40*F(1, 4)**2 > 0 and 14 - 6*F(1, 4) > 0, "positive factors")
    print("Quartic identity: all", len(lhs.a), "coefficients agree.")


def verify_large_cells():
    x = Poly(0, 1)  # 1/N, so R x = 1 + 8x
    scaled = (1+6*x)**2*H(2*x) - 2*(1+8*x)*(3+20*x)
    expected = x**2*(64 + 256*x - 1216*x**2 - 768*x**3 + 1152*x**4)
    require(not (scaled-expected).a, "full cotangent grid")
    require(256-1216*F(1, 44)-768*F(1, 44**2) > 0, "full grid margin")
    # The loss bound decreases with R. R/2 increases.
    a = sum(2*(8 if r % 2 else 1)*5*r**2 for r in range(1, 5))
    b = sum(2*(8 if r % 2 else 1)*F(100, 12)*r**4 for r in range(1, 5))
    require(a == 1000 and b < 15500, "lost same-species terms")
    margin = 26 - F(1000, 52) - F(15500, 52**2)
    require(margin > 0, "cut at N=44")
    print("Cotangent truncation: margin at R=52 is", margin)


def verify_small_cells():
    bounds = []
    for n in range(6, 44, 2):
        h = H(F(2, n))
        m = h - F(1, 5)
        require(m > 1 and m + 1/m < h, f"strict stability at N={n}")
        k = n//2 - 1
        z = [F(2*j, k)-1 for j in range(k+1)]
        heavy = [2*y+y**3 for y in z]
        x = [heavy[0]]
        for lo, hi in zip(heavy, heavy[1:]):
            require(lo < hi, "order")
            x.extend([(lo+hi)/2, hi])
        charges = [m, -1]*k + [m]
        require(len(x) == len(charges) == n-1, "block length")
        energy = -sum(charges[i]*charges[j]/(x[j]-x[i])**2
                      for i, j in combinations(range(n-1), 2))
        require(energy < -F(2, 5), f"open energy at N={n}")
        bounds.append((energy, n))
    value, n = max(bounds)
    print("All", len(bounds), "small cells have S < -2/5. Largest S =", value, "at N =", n)


if __name__ == "__main__":
    verify_quartic()
    verify_large_cells()
    verify_small_cells()
