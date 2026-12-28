"""Exact initial solution of the implicit system and comparison of competing profiles."""
if not __debug__: raise RuntimeError('Enable assertions.')
import sympy as s
R=s.Rational
x,h,z,v=s.symbols('x h z v')
p=1009
q2=s.sqrt(2);q3=s.sqrt(3);q6=s.sqrt(6)
P=(14*q3/3-5*q2)*x**2+(40*q2-34*q3)*x+184*q3/3-75*q2
a=s.radsimp(1/P.coeff(x,2))
A=s.expand(a**2/2)
B=-25*A/3
E=68*A/3
T=s.expand(1-a*P.coeff(x,1)/2)
C=s.expand(a*P.subs(x,-1))
U=s.expand(E-2*C-2*T*T)
Q=(x-1)*(x-2)*(x-R(7,3))
G=(140*q6-343)/3*(x-3)*(x-4)*(x-5)*(x-R(23,7))/(x+1)
assert s.cancel((x+1)*(Q-G)-P**2)==0
assert s.expand(a*P-((x+1)**2-2*T*(x+1)+C))==0
assert s.expand(A*Q-(A*(x+1)**3+B*(x+1)**2+E*(x+1)-20*A))==0
def local(r):
    tau=3*r/(1+r)
    g=(1+3*r+3*r**2)/6
    f=(1+r)**5-r**5
    k=h+U+a**2*(1+3*r)/2
    return 3*a**2*g*h-9*a**4*f/40-r*(1+tau)*k**2/2
D=s.expand(z*(h+U)-v+local(R(1,4))-local(R(1,8)))
assert D.coeff(h,2)==-R(7,60)
def red(x):
    y=s.expand(x).subs({q6:439*149,q3:149,q2:439})
    r,t=map(int,y.as_numer_denom())
    return r*pow(t,-1,p)%p
H={}
for j in range(8):
    ph=Q if j in [1,2] else G
    assert (P.subs(x,j)<0)==(s.true if j in [1,2] else s.false)
    y=s.expand(ph.subs(x,j))
    if j in range(1,6):assert y==0
    else:assert y<0
    H[j]=s.expand(A*ph.diff(x).subs(x,j)-U)
assert H[2]<H[5]<H[3]<H[1] and H[3]==H[4]
L=s.solve([D.subs(h,H[j]) for j in [2,3]],(z,v))
W=s.expand(D.subs(L))
assert s.expand(W+R(7,60)*(h-H[2])*(h-H[3]))==0
print('Initial parameters')
for y in [a,B,E,T,C,L[z],L[v]]:print(y,red(y))
print('Competing height differences')
for y in [s.expand(W.subs(h,H[1])),s.expand(-W.subs(h,H[5]))]:
    assert y<0
    print(y,red(y))
# Independent check of the Jacobian from the limiting polynomials.
aa,bb,ee,tt,cc=s.symbols('a B E T C')
var=[aa,bb,ee,tt,cc,z,v]
centre=dict(zip(var,[a,B,E,T,C,L[z],L[v]]))
Y=x+1
F=aa**2*Y**3/2+bb*Y**2+ee*Y
Fs=F-(Y**2-2*tt*Y+cc)**2/(2*Y)
UU=ee-2*cc-2*tt*tt
def loc0(r):
    tau=3*r/(1+r)
    g=(1+3*r+3*r**2)/6
    f=(1+r)**5-r**5
    k=h+UU+aa**2*(1+3*r)/2
    return 3*aa**2*g*h-9*aa**4*f/40-r*(1+tau)*k**2/2
VV=z*(h+UU)-v+loc0(R(1,4))-loc0(R(1,8))
func=[(F if j==2 else Fs).subs(x,j)-F.subs(x,1) for j in [2,3,4,5]]
func+=[VV.subs(h,(F if j==2 else Fs).diff(x).subs(x,j)-UU) for j in [2,3,4]]
J=s.Matrix([[red(s.expand(g.diff(y).subs(centre))) for y in var] for g in func])
print('Jacobian determinant from the limiting equations',J.det()%p)
assert J.det()%p==462
# Exact check of the elimination in one variable.
dQ=-(x-1)*(x-2)
dP=s.interpolate([(i,(i+1)*dQ.subs(x,i)/(2*P.subs(x,i))) for i in [3,4,5]],x).expand()
dG=(dQ-2*P*dP/(x+1)).diff(x)
test=s.expand(dG.subs(x,3)-dG.subs(x,4))
assert test==-R(54,5)+R(9,2)*q6
print('Derivative of the difference of slopes',test)
# Data for the square minor.
assert a>0
assert all(P.subs(x,j)>0 for j in (0,3,4,5,6,7))
assert [red(y) for y in [a,B,E,T,C,L[z],L[v]]]==[693,314,276,449,1001,971,769]
assert [red(W.subs(h,H[1])),red(-W.subs(h,H[5]))]==[734,853]
for j,tau in enumerate((R(1,3),R(3,5))):
    assert s.sqrt((3-tau)*(1+tau))==[4*q2/3,4*q6/5][j]
for j,coeff,rad in [(1,8,53),(2,3,217)]:
    w=coeff*(-9+5*q6)/23
    assert s.expand(-a*P.subs(x,j)-w)==0 and w>0
    assert red(w)==rad**2%1009
assert red(q6/4)*53%1009==217
assert 469**2%1009==1008
from math import comb
assert sum(comb(6,k)*3**(7-k-l)*(2 if k+l<=2 else 1) for k in range(1,5) for l in [0,1])==22869
