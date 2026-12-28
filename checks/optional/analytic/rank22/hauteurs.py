"""Rational checks of heights, signs and reductions at rank 22."""
if not __debug__:
    raise RuntimeError('Enable assertions.')
from itertools import product
from math import comb,isqrt
from sympy import Matrix, Rational as Q, symbols, Poly, prod, isprime
import jets

Y=symbols('Y')
r1,r2=Q(1,64),Q(1,32)
x=6*r1+r2
assert x==Q(1,8)
J=(2,3,4,5,7)
f=Poly((Y+5*x+sum(J))*prod(Y-x-j for j in J),Y)
U0,U1,U2,U3,U4,u5,u6=f.all_coeffs()[::-1]
assert (u5,u6)==(0,1)
assert all(f.eval(x+j)<0 for j in (0,1,6))
C=-U0/5
assert C>0
print('Degree-six polynomial',f.as_expr())
def h(j):return (f.diff().eval(x+j)/(x+j)-U2)/10
assert h(3)<h(5)<h(4)<h(2)
print("h3, h5, h4, h2",h(3),h(5),h(4),h(2))
def tau(rho):return 3*rho/(1+rho)
curv=r1*(1+tau(r1))-r2*(1+tau(r2))
assert curv<0
def diff(j):
    return curv*(h(j)-h(3))*(h(j)-h(4))/2
assert diff(2)<0 and diff(5)>0
print('Curvature',curv)
print('Degree-eight coefficients at levels 2 and 5',diff(2),diff(5))
expected={(j-hh,hh) for j in J for hh in (0,1) if 0<=j-hh<=6 and (j!=2 or hh==0) and (j!=5 or hh==1)}
assert len(expected)==7 and set(jets.base[:7])==expected
counts=[comb(6,k) for k,l in jets.base[:7]]
assert sum(counts)==101
print('Profiles',jets.base[:7],'counts',counts)
# No nonempty product of the four radicands is a square in Q.
Z=[3*(1+4*r) for r in (r1,r2)]
for exps in product(range(2),repeat=4):
    if any(exps):
        w=prod(q**e for e,q in zip(exps,[Q(3),C]+Z))
        a,b=w.as_numer_denom()
        assert a>0 and isqrt(a*b)**2!=a*b
print('Independent square classes',Q(3),C,*Z)
p=jets.p
assert p==1777 and isprime(p)
def mod(y):
    a,b=y.as_numer_denom()
    return int(a)*pow(int(b),-1,p)%p
assert mod(C)==jets.init[0]**2%p
assert [mod(q) for q in (U2,U3,U4)]+[1,1]==jets.init[1:]
assert mod(diff(2))==645 and mod(-diff(5))==1563
assert (jets.r**2-3)%p==0 and (jets.i**2+1)%p==0
jets.N=6
rh,loc,*_=jets.parameters([jets.P([v]) for v in jets.init],0,6)
gs=[]
for a,rho in enumerate((r1,r2)):
    t,_,g,_=loc[a]
    y=int((2*t*g)[0])
    assert y*y%p==mod((3-tau(rho))*(1+tau(rho)))
    assert int(t[0])==mod(tau(rho))
    gs.append(y)
print('p, c, U2, U3, U4, s, B2, square root of 3, i, g1, g2',p,*jets.init,jets.r,jets.i,*gs)
# The block Jacobian for the four level differences followed by the two
# splitting equations has this determinant (columns c,U2,U3,U4,s,B2).
def line(j):
    y=mod(x+j)
    return [-jets.init[0]*pow(y,-1,p),*[y**n*pow(10,-1,p) for n in (1,2,3)]]
M=Matrix([[(v-w)%p for v,w in zip(line(j),line(2))] for j in J[1:]])
det=(-M.det()*mod(h(4)-h(3)))%p
assert det==360
print('Jacobian determinant',det)
