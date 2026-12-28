"""Hand calculations from Sections 5 and 6. All tests are exact."""
from sympy import symbols, Rational, Poly, Matrix, factor, cancel, expand, prod, discriminant
from itertools import product
import jets

if not __debug__:
    raise RuntimeError("Enable assertions.")

# The fourth-order expansion and the example of the pentagon.
d, c, t, A0, X, D0 = symbols("d c t A0 X D0")
num = (1+2*d**2*(d*c-X**2))**2
den = 1-d**2*(d*c-X**2)**2/X**2
H2 = (num/den).series(d,0,5).removeO()+4*d**4*A0*X+(3+D0*d**2)*d**2*X**2
assert expand(H2-1-2*c*d**3-d**4*(X**4+D0*X**2+4*A0*X+c**2/X**2))==0
r = Rational
gain_D = r(3,4)*(r(13,8)-r(3,8))**2
gain_A = r(5,4)*(r(13,8)-r(27,8))**2
assert (gain_D,gain_A)==(r(75,64),r(245,64))
print("Shape gains at D and A",gain_D,gain_A)

# Grid factorization. Symbols x and u have the meanings of Section 5.
x,u=symbols('x u')
A=(u-r(5,2))*(u-3)*(u-r(7,2))*(u-4)
kappa=-3*(21632*x**2+109232*x+139035)/(64*(32*x+47))
U6=-10395*(24*x+79)/(16384*(32*x+47))
b=u**2+(6*x+13)*u+kappa
F=324864*x**2+972832*x-1107927
q=A*b
assert Poly(q,u).nth(5)==6*x
two=[r(23,8),r(31,8)]
assert factor(Matrix([[A.subs(u,j),x+j] for j in two]).det()-3*(32*x+47)/4096)==0
for point in two:
    assert cancel((q+U6*(x+u)).subs(u,point))==0
assert cancel((q+U6*(x+u)).subs(u,r(51,8))-945*F/(16384*(32*x+47)))==0
assert cancel(b.subs(u,6)-3*(2944*x**2+4688*x-24731)/(64*(32*x+47)))==0
assert F.subs(x,r(88,100))<0<F.subs(x,r(89,100))
assert F.subs(x,-r(31,8))>0>F.subs(x,-r(15,4))
zeros=[]
for k,l,h in product(range(6),range(3),range(2)):
    offset=k+r(l,2)+r(3,8)*h
    if (h==0 and A.subs(u,offset)==0) or (h==1 and (offset in two or offset==r(51,8))):
        zeros.append((k,l,h))
    else:
        assert offset<=6 and A.subs(u,offset)>0
assert sorted(zeros)==sorted(jets.base)
print("Selected profiles and strict inequalities",len(zeros),36-len(zeros))
assert [A.diff(u).subs(u,i) for i in [3,4]]==[r(1,4),r(3,4)]
assert expand(b.subs(u,4)-b.subs(u,3))==20+6*x
assert expand(b.subs(u,6)-b.subs(u,4))==46+12*x

# The shorter norm test in Section 6.
C=(x+3)*(x+4)*(2*x+5)*(2*x+7)*(8*x+23)*(8*x+31)*(32*x+117)/(256*(32*x+47))
assert cancel(C+q.subs(u,-x)/5)==0
assert discriminant(F,x)%13==0 and discriminant(F,x)%169!=0
assert [v for v in range(37) if F.subs(x,v)%37==0]==[8,22]
def mod37(v):
    a,b=C.subs(x,v).as_numer_denom()
    return int(a)*pow(int(b),-1,37)%37
assert (mod37(8),mod37(22))==(27,14)
assert 27*14%37==8 and pow(8,18,37)==36
print("Norm of c squared modulo 37",8)

# Section 6.2. Verify the three sums by using the actual stationary branches.
order=tuple(int(x)-1 for x in "12131121")
_,branches=jets.main(0,4,5,2)
w=tuple(int(ch=="A") for ch in "AADAAADD")
def P(a,b):
    v=list(w)
    if a: v[0],v[2]=v[2],v[0]
    if b: v[1],v[6]=v[6],v[1]
    assert (0,tuple(v)) in jets.words(order)
    L=jets.data(order,v,branches[0])[0]
    return [L[k] for k in (0,1,6)]
ref=P(0,0)
def diff(v,w):
    return [a-b for a,b in zip(v,w)]
r1,r2,r3=[diff(P(*pair),ref) for pair in [(1,0),(0,1),(1,1)]]
v=diff(diff(r3,r2),r1)
assert not v[0] and not v[2] and not v[1][0] and int(v[1][1])==1297-376
det=jets.cut(sum(r1[j]*(r2[(j+1)%3]*r3[(j+2)%3]-r2[(j+2)%3]*r3[(j+1)%3]) for j in range(3)))
assert list(map(int,det.coeffs()))==[0,188,679,86]
print("Three-sum determinant coefficients modulo 1297",list(map(int,det.coeffs())))
