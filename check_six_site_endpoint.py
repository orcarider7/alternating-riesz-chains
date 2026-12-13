"""Verify the six-site calculation by exact arithmetic. Python 3.9+, standard library.
The only use of a floating point number is the final display.
"""
from fractions import Fraction as F
from itertools import combinations
from math import sqrt


class Q:
    """Real quadratic field with elements a + b sqrt(238), embedded with positive root."""
    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Q) else Q(x)

    def __add__(self, other):
        y = Q.coerce(other)
        return Q(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        y = Q.coerce(other)
        return Q(self.a*y.a + 238*self.b*y.b, self.b*y.a + self.a*y.b)

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = Q.coerce(other)
        norm = y.a*y.a - 238*y.b*y.b
        return self * Q(y.a/norm, -y.b/norm)

    def __eq__(self, other):
        y = Q.coerce(other)
        return self.a == y.a and self.b == y.b

    def positive(self):
        if not self.a:
            return self.b > 0
        if not self.b or (self.a > 0) == (self.b > 0):
            return self.a > 0
        return (self.a > 0) == (self.a**2 > 238*self.b**2)

    def approx(self):
        return float(self.a) + float(self.b)*sqrt(238)


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def h(n):
    u = F(2, n)*(1-F(2, n))
    return 6+8*u+2*u*u


m0 = F(15, 2)
charges = [m0, -1, m0, -1, m0]
block = -sum(F(charges[i]*charges[j], (j-i)**2) for i, j in combinations(range(5), 2))
check(block == F(-43, 192), "open block")
check(h(4) == F(65, 8) and m0 < 8, "four-site threshold")
margins = [h(n)-m0-1/m0 for n in (6, 8)]
check(margins == [F(197, 810), -F(121, 1920)], "Hessian signs")
print("m=15/2: S5 =", block, "   Hessian margins =", *(str(x) for x in margins))

m = Q(F(319, 81), F(20, 81))
check(m*m-h(6)*m+1 == 0 and (m-m0).positive() and (8-m).positive(), "root")
r = (39*m)/(81*m-8)
check((r-F(13,27)).positive() and (F(1,2)-r).positive(), "amplitude range")
q = [m, Q(-1)]*3
v = [Q(0), r, Q(1), Q(0), Q(-1), -r]
d1, d2, d3 = Q(0), Q(0), Q(0)
# Differentiate csc^2 by using K'=-2K cot and K''=6K^2-4K.
# Both odd derivatives below include a factor sqrt(3). Each pair occurs once.
for i, j in combinations(range(6), 2):
    p = j-i
    k = (None, F(4), F(4,3), F(1), F(4,3), F(4))[p]
    cot_scaled = (None, 3, 1, 0, -1, -3)[p]   # sqrt(3) cot(p*pi/6)
    k1 = -2*k*cot_scaled
    k2 = 6*k*k-4*k
    k3 = (12*k-4)*k1
    w = -(q[i]*q[j])/3
    delta = v[j]-v[i]
    d1 += w*k1*delta
    d2 += w*k2*delta*delta
    d3 += w*k3*delta*delta*delta

check(d1 == 0 and d2 == 0, "stationarity and null direction")
check(d3 == 64*(33*m*r*(1-r)+r*r*r-m*m), "third variation")
check(d3.positive(), "exact third derivative sign")
print("Hessian endpoint: m =", m.approx(), " r =", r.approx())
print("All 15 pairs: E'(0) = E''(0) = 0. Exact sign E'''(0) > 0.")
print("E'''(0) (display only) =", d3.approx()/sqrt(3))
