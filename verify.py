"""Integer-only existence certificate for the Silver Twins. Python 3.9+.

Run without arguments to verify the three files, or pass a file of radii.
No third-party packages. No solver, floating-point calculations or assertions.
All radii are fractions of the inner core radius, in increasing order.
"""
from pathlib import Path
from math import comb
import sys

D = 10**200       # units used for the supplied approximate roots
B = 10**85        # upper bound on the infinity norm of the inverse Jacobian
R = 10**190       # upper bound 1/R on infinity norm of F
E = 10**100       # closed box of radius 1/E in normalized radii


def require(ok, message):
    if not ok:
        raise ValueError(message)


def certify(path, expected=None):
    lines = path.read_text(encoding='ascii').splitlines()
    n = len(lines)
    require(n in (2, 12, 100) and expected in (None, n), 'Wrong number of radii')
    require(all(len(s) == 202 and s.startswith('0.') and s[2:].isdigit()
                for s in lines), 'Expected 200 decimal places per radius')
    x = [int(s[2:]) for s in lines]
    gap = min(b-a for a, b in zip([0]+x, x+[D]))
    require(gap*E > 2*D, 'Radii not separated or too close to an endpoint')
    u = [z*z for z in x]
    d2 = D*D

    # J_ki = sign_i * (x_i/D)^(2k+2). Bound each inverse row by
    # the absolute coefficient sum of the Lagrange cardinal polynomial
    # at node u_i/D^2, divided by u_i/D^2. Cancel common denominators.
    for i, z in enumerate(u):
        numerator, denominator = d2, z
        for j, w in enumerate(u):
            if j != i:
                numerator *= d2+w
                denominator *= abs(z-w)
        require(numerator <= B*denominator, f'Inverse row {i+1} too large')

    # Enclose exact powers in multiples of 1/D, rounded outwards by integers.
    # The residual for row k is (alternating sum - 365/458) / (2k+3).
    lo, hi = x[:], x[:]
    for k in range(n):
        lo = [a*z//d2 for a, z in zip(lo, u)]
        hi = [(a*z+d2-1)//d2 for a, z in zip(hi, u)]
        left = sum(lo[1::2])-sum(hi[::2])
        right = sum(hi[1::2])-sum(lo[::2])
        residual = max(abs(458*v-365*D) for v in (left, right))
        require(residual*R <= 458*D*(2*k+3), f'Moment {k} outside bound')

    # T(y) = y - J(center)^(-1) F(y). Jacobian Lipschitz constant <= 2n^2.
    # B/R < 1/(2E), contraction constant < 1/2. Hence T maps the
    # closed box into itself and has a unique fixed point there.
    require(2*E*B < R and 4*n*n*B < E, 'Contraction inequalities failed')
    print(f'PASS  {n:3d} interfaces | degree {2*n-1:3d} | '
          f'{comb(2*n+2, 3):,} Cartesian moments | root within 10^-100')
    return gap


if __name__ == '__main__':
    if len(sys.argv) > 1:
        for name in sys.argv[1:]:
            certify(Path(name))
    else:
        for count in (2, 12, 100):
            certify(Path(__file__).with_name(f'radii-{count}.txt'), count)
