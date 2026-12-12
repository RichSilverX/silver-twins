"""Independent projection integration. Pure Python 3.9+, no packages.

This uses the actual projected path lengths of balls and evaluates the mask
directly at displaced points. No use of the zero-moment identities, projection
factor, leading-coefficient trick or inverse Jacobian in the quadrature.
The comparison at the end uses the separately certified theoretical value.
"""
from math import cos, pi, acos, sqrt, fsum
from pathlib import Path
from result import certificate
from verify import require


def gauss_unit(count):
    """Legendre quadrature on [0,1], roots found by Newton iteration."""
    for k in range(1, count+1):
        t = cos(pi*(k-.25)/(count+.5))
        for _ in range(15):
            p, prev = 1., 0.
            for j in range(1, count+1):
                p, prev = ((2*j-1)*t*p-(j-1)*prev)/j, p
            der = count*(prev-t*p)/(1-t*t)
            step = p/der
            if abs(step) < 5e-16:
                break
            t -= step
        else:
            raise ArithmeticError('Legendre root failed')
        yield (1+t)/2, 1/((1-t*t)*der*der)


N = 100
RADIUS, PADDED = 2., 2.005                      # cm
X = [float(v) for v in Path(__file__).with_name('radii-100.txt').read_text().splitlines()]
ANGLES = [cos(2*pi*j/(2*N+1)) for j in range(2*N+1)]
QUAD = [(sqrt(1-z*z), w*z*z) for z,w in gauss_unit(N+3)]


def weighted_volume(a, shift):
    """Integral of the mask times the projected chord length of a ball."""
    # Integrate 2*sqrt(a^2-b^2) b db dtheta with b=a*sqrt(1-z^2).
    # Angular averaging removes all odd powers of sqrt(1-z^2).
    # What remains has degree <= 202 in z on the padded disk.
    acc = []
    for s, weight in QUAD:
        b = a*s
        offset = 2*(b*b+shift*shift)/PADDED**2-1
        amplitude = 4*b*shift/PADDED**2
        if not shift:
            average = cos(N*acos(max(-1.,min(1.,offset))))
        else:
            average = fsum(cos(N*acos(max(-1.,min(1.,offset+amplitude*c))))
                           for c in ANGLES)/len(ANGLES)
        acc.append(weight*(1+average)/2)
    return 4*pi*a**3*fsum(acc)


def compare(shift_um):
    h = shift_um/10000
    require(abs(h) <= .005, 'Outside support guarantee')
    v = weighted_volume(RADIUS, h)
    # Common skin is removable in this ideal comparison. Evaluate the
    # uniform brass and layered cores separately to avoid forced cancellation.
    shells = fsum((1 if i%2 else -1)*weighted_volume(RADIUS*x, h)
                  for i,x in enumerate(X))
    return 8.50*v, 1.20*v+(10.36-1.20)*shells


if __name__ == '__main__':
    theory = float(certificate(N))
    rows = []
    print('Common shift (um)   Brass core (g)   Layered core (g)   Difference (g)')
    for shift in [0, 17, 37, 50]:
        a, b = compare(shift)
        rows.append((a,b))
        print(f'{shift:>12d} {a:19.10f} {b:18.10f} {a-b:17.10f}')
        require(abs((a-b)-theory) < 1.e-8, 'Projection discrepancy')
    # An asymmetric common blur over displacement vectors of these lengths.
    # By circular symmetry only the lengths matter for each term.
    aa, bb = [fsum(w*s for w,s in zip((.13,.17,.29,.41),col)) for col in zip(*rows)]
    print(f'Common four-point blur contrast = {aa-bb:.10f} g')
    require(abs(aa-bb-theory) < 1.e-8, 'Mixture discrepancy')
    bad = rows[0][0]-rows[-1][1]
    print(f'Negative control, 0 vs 50 um on different cores = {bad:.10f} g')
    require(abs(bad-theory) > 1.e-6, 'Negative control did not separate')
    print('PASS  Direct numerical checks, including failure of independent-shift invariance.')
