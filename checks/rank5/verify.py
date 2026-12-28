"""Rank five. Rational arithmetic, using a bordered Hessian for the three missing rows.
No stored matrices, pivots or approximate roots are needed. Python-flint 0.9.0.
"""
from flint import fmpq as Q, fmpq_mat as Mat
from itertools import combinations
if not __debug__:
    raise RuntimeError("Enable assertions.")

# A number in Q(sqrt(n)) is a + b*sqrt(n). We always use the positive sign
# in the contact formula. The two coefficients give both transformed rows.
class Quad:
    def __init__(self,a,b=0): self.a,self.b=Q(a),Q(b)
    def __add__(x,y):
        if not isinstance(y,Quad): y=Quad(y)
        return Quad(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x): return Quad(-x.a,-x.b)
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return -x+y
    def __mul__(x,y):
        if not isinstance(y,Quad): y=Quad(y)
        return Quad(x.a*y.a+n*x.b*y.b,x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def __eq__(x,y): return (x-y).a==0 and (x-y).b==0

class Complex:
    def __init__(self,a,b=0): self.x,self.y=a+Quad(0),b+Quad(0)
    def conj(self): return Complex(self.x,-self.y)
    def __mul__(z,w):
        if not isinstance(w,Complex): w=Complex(w)
        return Complex(z.x*w.x-z.y*w.y,z.x*w.y+z.y*w.x)
    __rmul__=__mul__
    def __add__(z,w):
        if not isinstance(w,Complex): w=Complex(w)
        return Complex(z.x+w.x,z.y+w.y)
    __radd__=__add__
    def __neg__(z): return Complex(-z.x,-z.y)
    def __sub__(z,w): return z+(-w)
    def __truediv__(z,w):
        if not isinstance(w,Complex): w=Complex(w)
        d=w*w.conj()
        assert d.x.b==d.y.a==d.y.b==0
        return z*w.conj()*(1/d.x.a)

# Use the rational 2 by 2 matrix representing multiplication for linear solves.
def solve(A,b):
    m=len(A)
    R=Mat([[c for x in row for c in (x.a,n*x.b)] for row in A]+
          [[c for x in row for c in (x.b,x.a)] for row in A])
    B=Mat([[z.a] for z in b]+[[z.b] for z in b])
    v=R.solve(B)
    return [Quad(v[2*j,0],v[2*j+1,0]) for j in range(m)]

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mix(xs,c): return [dot(row,c) for row in zip(*xs)]
# Forms are lists of (coefficient, m, l) for Re(coefficient*z_m*conj(z_l)).
def jet(terms,z):
    f=Quad(0)
    g=[Quad(0)]*6
    H=[[Quad(0)]*6 for _ in range(6)]
    for c,m,l in terms:
        a=z[m]*z[l].conj()*c
        f=f+a.x
        for i,s in [(m,1),(l,-1)]:
            if i==6: continue
            g[i]=g[i]-s*a.y
            for j,t in [(m,1),(l,-1)]:
                if j!=6: H[i][j]=H[i][j]-s*t*a.x
    return f,g,H

n=39  # The coefficients of the forms below are rational.
one=Complex(1)
I=Complex(0,1)
h=[]
for a in range(3):
    for b in range(3):
        k=(b-a)%3
        c=Complex([13,13,45][k],-[16,-16,0][k])/4
        h.extend([(c,6,6),(-c,a,6),(-c,6,b+3),(c,a,b+3)])
    # Terms involving an anchor cancel in the cyclic sum.
    for j,factor in [(0,2),(3,8)]:
        h.append((-I*factor,j+(a+1)%3,j+(a+2)%3))

phi=[[(1,6,6)]]
for m,l in combinations([0,1,3,4,6],2):
    if (m,l) not in [(0,1),(3,4)]: phi.append([(2,m,l)])
    if (m,l)!=(4,6): phi.append([(-I*2,m,l)])
constraints=[[(s,i,6) for i in range(j,j+3)]+[(-s,6,6)]
             for j in [0,3] for s in [one,-I]]
def transform(Y):
    return [[x.a for x in Y],[x.b for x in Y]]
def contact(i,j,k):
    A=[Q(2),Q(2),Q(9,2)][k]
    b=[-2,2,-I*3][k]
    c=[Complex(2,-3),Complex(-2,-3),-I*6][k]
    bu=Complex(3 if k==2 else 5,Quad(0,3 if k==2 else 1))/4
    u,v=bu/b,(-bu-A)/c
    z=[one]*7
    z[(i+1)%3],z[(i+2)%3]=-u,u
    z[3+(j+1)%3],z[3+(j+2)%3]=-v,v
    assert all((a*a.conj()).x==1 for a in z)
    assert u.y!=0 and v.y!=0
    return z
def variations(z):
    f,g,H=jet(h,z)
    assert f==0
    C=[jet(Q0,z) for Q0 in constraints]
    assert all(x==0 for x,_,_ in C)
    J=[r for _,r,_ in C]
    lm=solve([[dot(x,y) for x in J] for y in J],[dot(g,y) for y in J])
    assert mix(J,lm)==g
    L=[[H[i][j]-dot(lm,[c[2][i][j] for c in C]) for j in range(6)] for i in range(6)]
    # Variables are the six angles, then the four Lagrange multipliers.
    K=[L[i]+[-r[i] for r in J] for i in range(6)]+[[-a for a in r]+[Quad(0)]*4 for r in J]
    # The moving constraint affects both multiplier and angle equations.
    def delta(m,c):
        pair=[jet([(s*c,m,6)],z) for s in [one,-I]]
        values=[p[0] for p in pair]
        return [-dot(values,lm[:2])]+[-a for a in mix([p[1] for p in pair],lm[:2])]+[-a for a in values]+[Quad(0)]*2
    return K,[delta(0,1),delta(1,1),delta(4,I)]

U=[]; D=[]; Z=Mat(3,18)
for i in range(3):
    for j in range(3):
        k=(j-i)%3
        n=15 if k==2 else 39
        z=contact(i,j,k)
        K,V=variations(z)
        U.extend(transform([jet(f,z)[0] for f in phi]))
        D.extend(transform([v[0] for v in V]))
        Z[i,6*i+2*j],Z[i,6*i+2*j+1]=[(-2,39),(2,39),(0,10)][k]
U,D=Mat(U),Mat(D)
rows=[i for i in range(18) if i not in (5,11,17)]
A=Mat([[U[i,j] for j in range(15)] for i in rows])
assert Z*U==Mat(3,18)
assert A.det()==Q(303807105,479174066176)
print("Rank of the height differential: 15. Pivot:",A.det())
assert Z*D==Mat([[0,8,-3],[-8,0,-3],[8,-8,6]])*Q(105,26)
direction=[Q(-3,8),Q(3,8),Q(1)]
d=D*Mat([[a] for a in direction])
assert Z*d==Mat(3,1)
print("Compatibility fixes the perturbation coefficients -3/8 and 3/8.")
tail=[72,48,4]
B=A.solve(Mat([[-d[i,0]]+[-U[i,j+15]*tail[j] for j in range(3)] for i in rows]))
B=Mat(B.tolist()+[[0]+[v*int(j==k) for j,v in enumerate(tail)] for k in range(3)])
assert U*B==Mat([[-d[i,0],0,0,0] for i in range(18)])
W=[]
for i in range(3):
    for j in range(3):
        k=(j-i)%3
        n=15 if k==2 else 39
        z=contact(i,j,k)
        K,V=variations(z)
        G=[jet(f,z)[1] for f in phi]
        grad=[mix(G,[B[l,r] for l in range(18)])+[Quad(0)]*4 for r in range(4)]
        rhs=[a+b for a,b in zip(mix(V,direction)[1:],grad[0])]
        velocity=solve(K,[-x for x in rhs])
        W.extend(transform([dot(velocity,g) for g in grad[1:]]))
L=Z*Mat(W)
T=Mat([[-21,-31,2],[-31,-31,2],[52,20,-4]])
assert L==T*Q(315,52) and T.det()==840
print("Mixed derivative after projection, in units of 315/52:")
print(T)
print("Integer determinant:",T.det())
