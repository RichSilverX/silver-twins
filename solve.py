"""Regenerate the dimensionless interface radii. Python 3.9+, standard library.
Usage: python solve.py 100 > regenerated.txt
The starting guess and Newton iteration are heuristic. verify.py certifies a root
without relying on this solver, its seed, floating point, or its stopping rule.
"""
from decimal import Decimal as D, localcontext
from math import pi, sin
import sys


def solve(n, places=200):
    if n not in (2, 12, 100):
        raise ValueError('Choose 2, 12 or 100 interfaces.')
    with localcontext() as ctx:
        ctx.prec = places + n + 52
        q = D(365) / 458
        signs = [(-1 if i % 2 == 0 else 1) for i in range(n)]
        x = [D(sin(pi * (2*(i//2) + 2 + s*float(q)) / (2*n + 3)))
             for i, s in enumerate(signs)]
        for _ in range(20):
            u = [z*z for z in x]
            # Polynomial P(t) = product(t - u_i), coefficients in ascending order.
            c = [D(1)]
            for z in u:
                c = ([-z*c[0]] + [c[j-1] - z*c[j] for j in range(1, len(c))]
                     + [D(1)])
            rhs = [(q - sum(s*z**k for s, z in zip(signs, x))) / k
                   for k in range(3, 2*n+2, 2)]
            dx = []
            for i, z in enumerate(u):
                # Apply the inverse Vandermonde using the coefficients of
                # the cardinal polynomial P(t) / ((t-u_i) P'(u_i)).
                num, den, a = D(0), D(1), D(0)
                for j in range(n-1, -1, -1):
                    a = c[j+1] + a*z
                    num += rhs[j]*a
                    if j != i:
                        den *= z-u[j]
                dx.append(signs[i]*num / (den*z))
            if max(map(abs, dx)) < D(10)**(-places-6):
                return [format(z, f'.{places}f') for z in x]
            x = [z+d for z, d in zip(x, dx)]
            if not all(a < b for a, b in zip([0]+x, x+[1])):
                raise ArithmeticError('Newton iteration left the ordered region.')
    raise ArithmeticError('No convergence')


if __name__ == '__main__':
    print(*solve(int(sys.argv[1]) if len(sys.argv) > 1 else 100), sep='\n')
