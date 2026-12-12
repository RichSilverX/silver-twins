"""Reproduce the mass bounds and certify the ideal detector signal.
All inputs except the displayed conversions are integers or fractions.
Run python result.py in the extracted folder. No external dependencies.
"""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from verify import certify, require, D, E

L, A, S = Q('1.20'), Q('8.50'), Q('10.36')    # grams per cubic centimetre
FINE = Q('.925')
QSTAR = (A-L)/(S-L)
R = Q(2)                                      # inner radius, centimetres
OUT = Q('2.025')
PAD = Q('.005')                               # 50 micrometres
H = R+PAD


def atan_interval(m):
    # Alternating arctan series at 1/m. Partial sums bracket the limit.
    terms = [Q((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(31)]
    return sum(terms[:-1]), sum(terms)


a, b = atan_interval(5)
c, d = atan_interval(239)
pi_lo, pi_hi = 16*a-4*d, 16*b-4*c             # Machin identity
PI = (pi_lo+pi_hi)/2                          # display only
V = 4*R**3/3                                  # volumes divided by pi
W = 4*(OUT**3-R**3)/3
gross = (S*W+A*V)*PI
low = FINE*S*W*PI
high = low+FINE*S*QSTAR*V*PI


def certificate(n):
    path = Path(__file__).with_name(f'radii-{n}.txt')
    gap = certify(path, n)
    x = [int(s[2:]) for s in path.read_text(encoding='ascii').splitlines()]
    # First unmatched power p. Enclose exact powers of the supplied centres.
    p = 2*n+3
    lo, hi = x[:], x[:]
    for _ in range(p-1):
        lo = [a*z//D for a,z in zip(lo,x)]
        hi = [(a*z+D-1)//D for a,z in zip(hi,x)]
    # Each true radius differs by < 1/E, and t^p is p-Lipschitz on [0,1].
    lower = Q(sum(lo[1::2])-sum(hi[::2]), D)-QSTAR-Q(n*p,E)
    upper = Q(sum(hi[1::2])-sum(lo[::2]), D)-QSTAR+Q(n*p,E)
    require(lower <= upper < 0, 'Expected negative first difference')
    # Projection contributes the angular average of sin(theta)^(2n).
    angular = prod(Q(2*k, 2*k+1) for k in range(1,n+1))
    scale = 4*(S-L)*R**3/p * angular * (R/H)**(2*n)
    raw_lo, raw_hi = -upper*pi_lo*scale, -lower*pi_hi*scale
    multiplier = 4**(n-1)
    best_lo, best_hi = multiplier*raw_lo, multiplier*raw_hi
    print(f'      Smallest radial interval (um) ~ {float(Q(gap,D)*R*10000):.9f}')
    print(f'      Power contrast {float(raw_lo):.12e} g | optimal {float(best_lo):.12f} g')
    if n == 100:
        require(Q('0.931876655228') < best_lo <= best_hi < Q('0.931876655229'),
                'Optimal contrast outside certified interval')
        require(Q('2.31963306502e-60') < raw_lo <= raw_hi < Q('2.31963306503e-60'),
                'Power contrast outside certified interval')
        # Rounding weights to 4096 levels, no spatial discretization or other error.
        quantized_floor = best_lo - (S*W+A*V)*pi_hi/4095
        require(quantized_floor > Q('0.8591'), '12-bit floor failed')
        # Perturb each internal boundary by at most 0.1 micrometre.
        # This bounds the L1 change in projected mass for ANY [0,1] weight.
        tau = Q(1,100000)
        require((Q(gap,D)-Q(2,E))*R > 2*tau, 'Intervals could cross')
        change = 4*pi_hi*(S-L)*tau*sum((R*(Q(a,D)+Q(1,E))+tau)**2 for a in x)
        require(quantized_floor-change > Q('0.62'), 'Tolerance floor failed')
        print(f'      Leading coefficient ratio {multiplier:,}')
        print(f'      12-bit weight contrast lower bound > 0.8591 g')
        print(f'      With 0.1 um interface errors, floor > 0.62 g (change <= {float(change):.6f} g approx.)')
    return (best_lo+best_hi)/2


if __name__ == '__main__':
    require(QSTAR == Q(365,458), 'Material mismatch')
    print(f'Gross mass {float(gross):.9f} g | fine silver {float(low):.9f} to {float(high):.9f} g')
    print(f'Gap {float(high-low):.9f} g | ratio {float(high/low):.9f}')
    print(f'Minimax absolute error given shared data {float((high-low)/2):.9f} g')
    for n in (2,12,100):
        certificate(n)
