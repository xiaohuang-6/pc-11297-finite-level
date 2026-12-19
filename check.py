"""Exact degree-13 auxiliary polynomial for the radius-2.57273 star."""
from fractions import Fraction as F
from math import factorial
def C(n,k):
    return factorial(n)//(factorial(k)*factorial(n-k))
def check(x):
    if not x: raise ArithmeticError

coeff=[998000,1929302,2501328,2740788,2367754,1771401,923456,384228,
       0,0,0,93112,57026,47369]
degree=len(coeff)-1
R=F(257273,100000)
cap=F(349,500)
check(1-2/R**2 < cap)
check(R**2<8)
check(min(coeff)>=0)
f1=sum((i+1)*c for i,c in enumerate(coeff))
check(f1 < 58*coeff[0])
print('cap',cap,'ratio',F(f1,coeff[0]))
# U_k(x) = sum_j (-1)^j C(k-j,j) (2x)^(k-2j).
power=[0]*(degree+1)
for k,c in enumerate(coeff):
    for j in range(k//2+1):
        power[k-2*j]+=(-1)**j*c*C(k-j,j)*2**(k-2*j)
check(sum(power)==f1)
# Shift x = -1 + (1+cap)t, then convert power basis to Bernstein.
a=[(1+cap)**j*sum(C(i,j)*power[i]*(-1)**(i-j)
   for i in range(j,degree+1)) for j in range(degree+1)]
b=[sum(a[j]*F(C(i,j),C(degree,j)) for j in range(i+1))
   for i in range(degree+1)]
def certify(b,d=0):
    if max(b)<0: return 1,d
    check(d<20)
    left=[b[0]]
    right=[b[-1]]
    while len(b)>1:
        b=[(x+y)/2 for x,y in zip(b,b[1:])]
        left.append(b[0])
        right.append(b[-1])
    l,u=certify(left,d+1)
    r,v=certify(right[::-1],d+1)
    return l+r,max(u,v)
print('negative on [-1,349/500], terminal intervals and depth',certify(b))
print('at most 57 positive-weight neighbors')

# Illustrative finite independent-set algebra check. Use masks for subsets.
# Star with eight possible neighbors in four mutually exclusive pairs.
def submasks(mask):
    s=mask
    while True:
        yield s
        if not s:
            return
        s=(s-1)&mask

sets=[m for m in range(256) if not (m & (m>>1) & 85)]
check(len(sets)==81)
value={m: F(1,1+bin(m).count('1')) for m in sets}
coef={m:sum((-1)**bin(m^s).count('1')*value[s] for s in submasks(m)) for m in sets}
for m in sets:
    check(sum(coef[s] for s in submasks(m))**2==value[m]**2)
    for ball in (0,3,45,85,255):
        empty=sum((-1)**bin(s).count('1') for s in submasks(m&ball))
        check(empty==int(not (m&ball)))
print('reduced indicator and square-root interpolation checks',len(sets))
