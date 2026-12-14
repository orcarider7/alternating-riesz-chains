"""Checks for the long-period limit in Section 7. Python 3.9+, standard library.

The finite exponential identities and the tent integral use rational arithmetic.
The quantile experiment uses floating point. Its roots are for specified trial
blocks only. No finite computation here establishes the continuum limit.
"""
from fractions import Fraction as F
from math import atan, erfc, exp, fsum, pi, sqrt


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def completion(gaps, m, z):
    # z = exp(-s), with integer gaps so every exponential is rational.
    x = [0]
    for d in gaps:
        x.append(x[-1] + d)
    n = len(gaps)
    q = [m if i % 2 == 0 else -1 for i in range(n + 1)]
    u = [sum(v*z**abs(xi-xj) for v, xj in zip(q, x)) for xi in x]
    a, b = (m-1)/2, (m+1)/2
    field = sum(v*w for v, w in zip(q, u))
    deficit = m*m - field
    squared = ((u[0]-m)**2 + (u[-1]-m)**2)/2
    for i, d in enumerate(gaps):
        t = (1-z**d)/(1+z**d)
        deficit += a*a/t + b*b*t
        squared += t*(u[i]+u[i+1]-2*a/t)**2/4
        squared += (u[i]-u[i+1]-2*(-1)**i*b*t)**2/(4*t)
    check(deficit == squared and squared >= 0, "exponential gap completion")
    check(sum(v*v for v in q) == m*m+n*(a*a+b*b), "diagonal term")


def direct_trial(x):
    # Open energy at a fixed shape is -A*m^2+C*m-B, heavy at both ends.
    def contributions(parity):
        return fsum((x[j]-x[i])**-2 for i in range(parity, len(x), 2)
                    for j in range(i+2, len(x), 2))
    A, B = contributions(0), contributions(1)
    C = fsum((x[j]-x[i])**-2 for i in range(len(x))
             for j in range(i+1, len(x), 2))
    m = (C+sqrt(C*C-4*A*B))/(2*A)
    return (len(x)+1)*(m+1/m-6)


def quantile(p):
    # The trial is the equal mixture of standard normal and standard Cauchy.
    if p == 0.5:
        return 0.
    if p > 0.5:
        return -quantile(1-p)
    lo, hi = -2/p, 0.
    for _ in range(64):
        mid = (lo+hi)/2
        cdf = 0.25*erfc(-mid/sqrt(2)) + 0.5*atan(-1/mid)/pi
        if cdf < p:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def mixture_coefficient():
    # D from the Fourier transform (exp(-|k|)+exp(-k*k/2))/2.
    D = 11/8 - exp(0.5)*sqrt(pi/2)*erfc(1/sqrt(2))
    # Midpoint quadrature in x=tan(theta), using symmetry.
    from math import tan
    h = pi/(2*8192)
    nodes = (tan((j+0.5)*h) for j in range(8192))
    def density(x):
        return (1/(pi*(1+x*x))+exp(-x*x/2)/sqrt(2*pi))/2
    cubic = 2*h*fsum(density(x)**3*(1+x*x) for x in nodes)
    return 12*D/(pi*pi*cubic)


def main():
    count = 0
    for m in (F(1), F(35, 6), F(6), F(8)):
        for z in (F(1, 10), F(1, 2), F(9, 10), F(99, 100)):
            for gaps in ([1, 1], [2, 1, 3, 4], [1, 5, 2, 2, 7, 3]):
                completion(gaps, m, z)
                count += 1
    L = F(3, 2)
    tent = (L/4 - L/2)*(1-L/2)+(1-L/2)**2/2
    check(F(1, 2)-tent == F(9, 16), "tent integral")
    print(count, "exact exponential checks. Tent moment bound:", F(1, 2)-tent)
    print("Bounds for the limiting coefficient:", 12, 24*sqrt(3)/pi)
    target = mixture_coefficient()
    print("Trial coefficient for the Gaussian-Cauchy mixture:", format(target, ".9f"))
    print("   N    direct trial root in scaled coordinates")
    errors = []
    for N in (32, 64, 128, 256, 512, 1024):
        y = direct_trial([quantile(j/N) for j in range(1, N)])
        errors.append(abs(y-target))
        print(f"{N:4d}    {y:.9f}")
    check(all(e > f for e, f in zip(errors, errors[1:])) and errors[-1] < 0.08,
          "trial convergence diagnostic")


if __name__ == "__main__":
    main()
