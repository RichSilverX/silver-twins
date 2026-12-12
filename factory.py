"""The Silver Twins | A manufacturing example
Save as factory.py and run with Python 3.9+. No packages needed.
This example uses a continuum model of a lightweight printed sphere.
It predicts an ideal signal. It does not model a real scanner.
"""
from math import pi, sqrt
from fractions import Fraction as Q

R, D = 2.0, 2.005    # cm, with 50 micrometres of displacement allowance
rho, e = 1.0, 0.1    # target density and deviations in g / cm^3

# The too-dense region a < r/R < b contains half the volume and half
# the second radial moment. Write b^3 = a^3 + 1/2, then require
# (a^3 + 1/2)^5 = (a^5 + 1/2)^3. The equivalent function
# (a^3+1/2)^(5/3) - a^5 - 1/2 is strictly increasing inside the domain.
def residual(a):
    return (a**3 + Q(1,2))**5 - (a**5 + Q(1,2))**3

lo, hi = Q(0), Q(3,4)
for _ in range(120):
    m=(lo+hi)/2
    if residual(m)<0:
        lo=m
    else:
        hi=m
assert residual(lo)<0<residual(hi)
a=float((lo+hi)/2)
b=(a**3+0.5)**(1/3)
V=4*pi*R**3/3
print('Transition radii (mm)',R*10*a,R*10*b)
print('Target mass (g)',V*rho)
print('Mass redistributed (g)',V*e/2)
print('Rotational inertia (g cm^2)',0.4*rho*V*R**2)
print('Mass check, residual fraction',2*(b**3-a**3)-1)
print('Inertia check, residual fraction',2*(b**5-a**5)-1)

# Full weighted projected mass of a uniform unit-density ball of radius r,
# with center displaced by h in the detector plane. Integrate over its
# volume using E[s^2]=2r^2/5 and E[s^4]=8r^4/35 for projected radius s.
def scan(r,h,mode):
    vol=4*pi*r**3/3
    m2=2*r*r/5
    m4=8*r**4/35
    u1=(m2+h*h)/D**2
    u2=(m4+4*m2*h*h+h**4)/D**4
    return vol*[1,u1,1-4*u1+4*u2][mode]

def readings(h,mode):
    full=scan(R,h,mode)
    band=scan(b*R,h,mode)-scan(a*R,h,mode)
    return rho*full,(rho-e)*full+2*e*band

for mode,label in enumerate(['all equally','favor the rim','center and rim']):
    print(label)
    for shift in [0,25,50]:
        ref,part=readings(shift/10000,mode)
        print('  shift (um)',shift,'target, part, absolute difference (g)',
              round(ref,10),round(part,10),round(abs(ref-part),10))
        if mode<2:
            assert abs(ref-part)<1e-12
        else:
            expect=4*e*V*(R/D)**4*(8/35)*(1-2*(b**7-a**7))
            assert abs(ref-part-expect)<1e-12
# The center-and-rim scores both increase with |h|^2 because the
# coefficient -4/D^2 + 32 R^2/(5D^4) is positive. Even with independent
# shifts up to 50 micrometres their attainable intervals stay apart.
assert -4/D**2+32*R**2/(5*D**4)>0
lowest_target=readings(0,2)[0]
highest_part=readings(0.005,2)[1]
print('Minimum separation under independent shifts (g)',lowest_target-highest_part)
print('Midpoint threshold (g)',(lowest_target+highest_part)/2)
assert highest_part+.18<10.308<lowest_target-.18
print('PASS')
