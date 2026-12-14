"""Independent floating-point check of the fourth-order descent path.

Evaluate the periodized energy using all unordered pairs, at unit spacing.
The five equally spaced phases integrate trigonometric polynomials of degree
at most four exactly before rounding. See check_all_periods.py for the proof
identity and exact finite-block checks. Python 3.9+, standard library.
"""
from itertools import combinations
from math import cos, sin, pi, sqrt, fsum, isclose


def harmonic_data(n):
    t = 2/n
    u = t*(1-t)
    h = 6+8*u+2*u*u
    m = (h+sqrt(h*h-4))/2
    b = m*(1-6*t*t+4*t**3)/(m-2*u*u)

    def gprime(x):
        return (2*x/90-(2*x)**3/36+(2*x)**4/48-(2*x)**5/240)/32

    def oprime(x):
        return x/90 - x**3/36 + x**4/48 - x**5/240 - gprime(x)

    a, c, d = gprime(2*t)-2*gprime(t), oprime(2*t), oprime(t)
    l0 = 3*(m*m*a-m*(b*b*c-2*b*d))
    l1 = 3*(b*b*a-m*(c-2*b*d))
    x = 2*t
    e = 2*(x*(1-x))**2
    m00, m11, m01 = m-m*m*e, m-e, -m*(1-6*x*x+4*x**3)
    factor = -32/(m00*m11-m01**2)
    B = (factor*(m11*l0-m01*l1), factor*(m00*l1-m01*l0))
    p = 1+3*t+16*t**2+4*t**3-40*t**4+12*t**5+14*t**6-6*t**7
    target = (-m*b*b*t**5*(1-t)**3*(2+u)**2*p /
              (64*(1+2*u)**2*(1-3*t)*(4+3*t-5*t*t)))
    return m, b, B, target


def coefficients(n, m, b, B, phase):
    q, v, w = [], [], []
    for j in range(n):
        psi = 2*pi*j/n + phase
        q.append((-1 if j % 2 else m))
        v.append(pi/n * (b if j % 2 else 1) * cos(psi))
        w.append(pi**2/n * B[j % 2] * sin(2*psi))
    terms = [[], [], [], []]
    for i, j in combinations(range(n), 2):
        z = pi*(j-i)/n
        f = sin(z)**-2
        f1 = -2*f*cos(z)/sin(z)
        f2 = 6*f*f-4*f
        f3 = (12*f-4)*f1
        f4 = (12*f-4)*f2+12*f1*f1
        d, e = v[j]-v[i], w[j]-w[i]
        weight = -2*pi**2*q[i]*q[j]/n**3
        terms[0].append(weight*f1*d)
        terms[1].append(weight*(f1*e+f2*d*d/2))
        terms[2].append(weight*(f2*d*e+f3*d**3/6))
        terms[3].append(weight*(f2*e*e/2+f3*d*d*e/2+f4*d**4/24))
    return [fsum(values)/(2*pi**6) for values in terms]


if __name__ == "__main__":
    for n in (8, 10, 12, 16, 20, 44):
        m, b, B, target = harmonic_data(n)
        rows = [coefficients(n, m, b, B, 2*pi*j/5) for j in range(5)]
        residual = max(abs(x) for row in rows for x in row[:3])
        mean = fsum(row[3] for row in rows)/len(rows)
        if residual > 1e-12 or not isclose(mean, target, rel_tol=1e-8) or mean >= 0:
            raise ArithmeticError((n, residual, mean, target))
        print(f"N={n:2d}   mean={mean:.12g}   target={target:.12g}   "
              f"max low-order residual={residual:.2g}")
