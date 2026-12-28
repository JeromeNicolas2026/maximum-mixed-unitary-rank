"""Exact checks of the determinant, height differences and specialization at ranks 25 to 29."""
if not __debug__:
    raise RuntimeError('Enable assertions.')
from itertools import product
from math import comb, isqrt
from sympy import Matrix, Rational as Q, symbols, rem, factor, invert, discriminant, isprime, resultant
import jets

X=symbols('X')
F=324864*X**2+972832*X-1107927
lo,hi=Q(88016842575,10**11),Q(88016842576,10**11)
assert F.subs(X,lo)<0<F.subs(X,hi)
D=discriminant(F,X)
def carre(y):
    a,b=y.as_numer_denom()
    return a>=0 and isqrt(a*b)**2==a*b
assert not carre(D) and not carre(D/3)
s,T=Q(1,2),Q(3,8)

profiles=jets.base
all_prof=list(product(range(6),range(3),range(2)))
def row(profile):
    k,l,h=profile
    Y=X+k+s*l+T*h
    return [1,Y,Y**2,Y**3,Y**4,l*Y,h*Y,Y**6]
def red(v):return rem(v,F,X)
def det(M):return factor(M.det(method="domain-ge"))
M=Matrix([row(prof) for prof in profiles])
m=det(M[:7,:7])
a=det(M[:8,:])
b=det(M[list(range(7))+[8],:])
assert factor(m-9*(X+3)*(32*X+47)/32768)==0
assert a==0 and factor(b-8505*(X+3)*F/536870912)==0
print('Minors',m,a,b)
# Cramer's rule modulo the irreducible trinomial.
U=[]
for j in range(7):
    N=M[:7,:7].copy()
    N[:,j]=-M[:7,7]
    U.append(red(red(det(N))*invert(m,F,X)))
def bounds(y):
    v=red(y)
    return [v.subs(X,z) for z in (lo,hi)]
assert max(bounds(U[0]))<0 and U[5]==0
excluded=set()
for prof in all_prof:
    h=red((Matrix([row(prof)])*Matrix(U+[1]))[0])
    if prof in profiles:assert h==0
    else:
        assert max(bounds(h))<-5
        excluded.add(prof)
assert len(excluded)==27 and excluded==set(product(range(6),range(3),range(2)))-set(profiles)
count=[comb(5,k)*comb(2,l) for k,l,j in profiles]
assert sum(count)==116
print('Maximizing profiles',profiles)
print('Counts',count,"total",sum(count))
print('U0 negative, U5 zero and difference multiplied by Y strictly below −5 for the other 27 profiles')
# K = Q(X)/(F). Norms certify independence of the square classes.

C=-U[0]/5
def norm(y):
    y=red(y)
    # The expressions used here are nonconstant affine functions.
    assert y.diff(X)!=0 and y.diff(X,2)==0
    return resultant(F,y,X)/324864
nc=norm(C)
assert nc>0 and not carre(nc)
print('Norm of c²',nc)
# Specialization of the initial data in F_p.
p=jets.p
x,c,s0,*u=jets.init
assert p==1297 and isprime(p)
def mod(y):
    a,b=y.subs(X,x).as_numer_denom()
    return (int(a)*pow(int(b),-1,p))%p
assert mod(F)==0 and mod(F.diff(X))!=0 and mod(m)!=0
assert [mod(v) for v in U[2:]]==u
assert mod(C)==c*c%p and mod(s)==s0 and mod(T)==jets.T
assert all(mod(row(q)[1]) for q in profiles)
assert (jets.r**2-3)%p==0 and (jets.i**2+1)%p==0
print('p, x, c, s, t, square root of 3, i',p,x,c,s0,jets.T,jets.r,jets.i)
jets.N=6
from verifier import PENT, ORDRES
for r in sorted(ORDRES):
    q=ORDRES[r].count('*')
    j=PENT[r]
    d={-1:0,1:2*s,2:T}[j]
    rho=(X-d/2)/(5+2*s+T+q-d)
    assert min(bounds(rho))>0
    Z=3*(1+4*rho)
    assert norm(Z)<0
    jets.pent=j
    rh,loc,*_=jets.parameters([jets.P([v]) for v in jets.init],q,5)
    g=int((2*loc[0]*loc[2])[0])
    assert (g**2*mod(1+rho)**2-mod(Z))%p==0
    assert int(rh[0])==mod(rho)
    print('Rank, norm of Z, g, rho, tau',r,norm(Z),g,mod(rho),int(loc[0][0]))
print('U2 through U6',u)
# Derivatives of the differences (P_j−P_0)/10 before lifting the series.
J=[]
inv10=pow(10,-1,p)
for k,l,h in profiles:
    y=mod(row((k,l,h))[1])
    U2,U3,U4,U5,U6=u
    dY=5*y**4+3*U4*y*y+2*U3*y+U2+5*c*c*pow(y,-2,p)
    J.append([dY,-10*c*pow(y,-1,p),l*dY,y,y*y,y**3,l,h])
J=Matrix([[(v-w)*inv10 % p for v,w in zip(r,J[0])] for r in J[1:]])
assert J.det()%p==823
print('Jacobian determinant for the fourth-order height differences',J.det()%p)
# Linear response of the pentagon from the inverse angular Hessian.
from sympy import pi,cos,sin
for angles,chi in (([0,1,1,-1,-1],5),([0,1,2,-2,-1],3)):
    v=[n*pi/3 for n in angles]
    J=Matrix(5,5,lambda i,j:0 if i==j else (-1 if (i-j)%5 in (1,4) else 1)*cos(v[i]-v[j]))
    for k in range(5):J[k,k]=cos(v[k])-sum(J.row(k))
    assert all(J[:k,:k].det()>0 for k in range(1,6))
    b=Matrix([sin(z) for z in v])
    assert (b.T*J.inv()*b)[0]==chi
    print('Pentagon response',angles,chi)
def gain(r,chi):return chi*(Q(13,8)-3*r**2/2)**2/4
assert Q(9,40)*(Q(3,2)**5-Q(1,2)**5)+gain(Q(1,2),3)-gain(Q(3,2),5)==-Q(611,640)
print('Pentagon coefficient J', -Q(611,640))
