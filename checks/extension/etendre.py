"""Extension simultanée des bases 8, 9 et 10."""
from pathlib import Path
import sys
a0=int(sys.argv[1])
assert a0 in (8,9,10)
l=a0-5
import data6 as ext
sys.path.insert(0,str(Path(sys.argv[2]).resolve()))
import base
from boules import arb, acb, arb_mat, Q, newton, krawczyk
I0=[i for i in range(40) if i not in (9,11,15,18,20,32,37)]
if not __debug__:raise RuntimeError('Assertions nécessaires')
data0=[r for r in base.data if r[3]==0]
if l==3:
    I=I0[2:]
else:
    I=I0
    ext.ref="11"+ext.ref
    ext.ties=[(j+2,k) for j,k in ext.ties]
    ext.act=[j+2 for j in ext.act]
assert len(data0)==40 and len(base.data)==20*(l+1)
if l!=4:
    from pivots import I as kept
    assert I0==kept
else:
    from p1 import I as kept
    assert I0==kept
p=6
def coeffs(i):
    pr,m1,k,g,z,P,mu=data0[i]
    W=sum(z[5:])/l
    return [v/P*base.d for v in z[:5]+[W]]+[acb(mu/base.u)]
X=[coeffs(i) for i in I]
n=len(X)
m=6*p+6
assert n==(31 if l==3 else 33)
assert len(set(ext.act))==len(ext.act)==2*p+1 and all(0<=i<n for i in ext.act)

# Système de 2p+1 équations de champ, coefficient final réel.
def system(c):
    out=[]
    for j in ext.act:
        h=X[j]
        re=sum(c[2*i]*h[i].real-c[2*i+1]*h[i].imag for i in range(p))+c[-1]*h[p].real
        im=sum(c[2*i]*h[i].imag+c[2*i+1]*h[i].real for i in range(p))
        out.append(re*re+im*im-1)
    return out
seed=newton(system,[arb(v) for v in ext.init],tol=arb("1e-125"))
ok,root=krawczyk(system,seed,arb("1e-110"))
assert ok
co=[acb(x,y) for x,y in zip(root[::2],root[1::2])]+[acb(root[-1])]
H=[sum(a*b for a,b in zip(row,co)) for row in X]
assert len(co)==p+1 and abs(co[-1])>0
mn=min(abs(v).lower() for v in H)
mx=max(abs(H[j]).upper() for j in range(n) if j not in ext.act)
print("Champs. Inclusion, nombre d'égalités, plus petit module, plus grand module inactif",ok,len(ext.act),mn.str(8),mx.str(8))
assert mn>Q(74,1000) and mx<Q(84,100)

# Une lettre D pour tout champ et une lettre A pour les champs de module 1.
g=Q(15).sqrt()/2
def tri(i):
    u=H[i]
    t=abs(u) if i not in ext.act else arb(1)
    if i in ext.act:
        y=Q(1,2)
    else:
        def phi(q):
            return q*(Q(1,2)-g*((3-q)/(1+q)).sqrt())+t
        y=t/3
        for _ in range(12):
            der=Q(1,2)-g*((3-y)/(1+y)).sqrt()+2*g*y/((1+y)*((3-y)*(1+y)).sqrt())
            y=(y-phi(y)/der).mid()
        eps=arb("1e-96")
        assert 0<y-eps<y+eps<Q(1,2)
        assert phi(y-eps)>0 and phi(y+eps)<0
        y=y+arb(0,eps)
    a=(y-1)/2
    v=acb(a,(1-a*a).sqrt())
    z=[u/t,(u/t)*v,(u/t)*v.conjugate()]
    return [[z[(l-k)%3] for l in range(3)] for k in range(3)]+[[u/t]*3]
Y=[tri(i) for i in range(n)]

def flatten(L):
    return [x for v in L for x in (v.real,v.imag)]
def values(i,z):
    return flatten([z[k].conjugate()*z[(k+1)%3] for k in range(3)]+[a.conjugate()*b for a in X[i] for b in z])
def diff(x,y):
    return [u-v for u,v in zip(x,y)]
def sel(A,rows,cols):
    assert all(0<=i<A.nrows() for i in rows)
    assert all(0<=k<A.ncols() for k in cols)
    return arb_mat([[A[i,j] for j in cols] for i in rows])
def solve(A,B):
    assert A.nrows()==A.ncols() and abs(A.det())>0
    return A.solve(B)
ref=list(map(int,ext.ref))
assert len(ref)==n and all(0<=k<3 for k in ref)
assert len(ext.ties)==len(set(ext.ties))==4*p+5
assert all(0<=i<n and 0<=k<3 and k!=ref[i] for i,k in ext.ties)
J=ext.ties+[(i,3) for i in ext.act]
assert len(J)==m

# Les m équations de hauteur, m+6 paramètres. Les 6 derniers ne sont pas hermitiens.
def height(i,k):
    return diff(values(i,Y[i][k]),values(i,Y[i][ref[i]]))
A=arb_mat([height(i,k) for i,k in J])
free=sorted(set(range(m+6))-set(ext.HM))
assert len(free)==len(ext.vel)==6
cap=sel(A,range(m),ext.HM)
print("Mineur de rang",m,"des hauteurs",cap.det().str(7))
assert 16800000<cap.det()<16900000
w=solve(cap,-sel(A,range(m),free)*arb_mat([[v] for v in ext.vel]))
v=[None]*(m+6)
for j,k in enumerate(ext.HM):
    v[k]=w[j,0]
for j,k in enumerate(free):
    v[k]=arb(ext.vel[j])
gap=min((-sum(a*b for a,b in zip(height(i,k),v))).lower() for i in range(n) for k in range(3) if k!=ref[i] and (i,k) not in J)
print("Perte minimale des autres décalages",gap.str(8))
assert gap>arb("7.56e-5")

# Stationnarité et hessiennes sur les maxima du problème local.
tr=range(3)
def hessian(i,k):
    z=Y[i][k]
    a=[acb(Q(1,2),-g)*z[j].conjugate()*z[(j+1)%3] for j in tr]
    b=[H[i].conjugate()*u for u in z]
    L=arb_mat(3,3)
    for j in tr:
        residual=(a[j]-a[j-1]-b[j]).imag
        assert residual.contains(0) and abs(residual)<arb("1e-80")
        L[j,j]=-(a[j]+a[j-1]+b[j]).real
        L[j,(j+1)%3]=L[(j+1)%3,j]=a[j].real
    assert L[0,0]<0 and sel(L,range(2),range(2)).det()>0 and L.det()<0
    return L
hs={(i,k):hessian(i,k) for i in range(n) for k in range(3+(i in ext.act))}
print('Hessiennes définies négatives',len(hs))
coef=[acb(x,-y) for x,y in zip(v[::2],v[1::2])]
def dz(i,k):
    z=Y[i][k]
    a=[coef[j]*z[j].conjugate()*z[(j+1)%3] for j in tr]
    b=[sum(X[i][l].conjugate()*coef[3+3*l+j] for l in range(p+1))*z[j] for j in tr]
    grad=arb_mat([[(a[j]-a[j-1]-b[j]).imag] for j in tr])
    w=-hs[i,k].solve(grad)
    return [acb(0,w[j,0])*z[j] for j in tr]
Z={key:dz(*key) for key in hs}
def deriv(i,k):
    y,z=Y[i][k],Z[i,k]
    return flatten([z[j].conjugate()*y[(j+1)%3]+y[j].conjugate()*z[(j+1)%3] for j in tr]+[a.conjugate()*b for a in X[i][:p] for b in z])
B=arb_mat([diff(deriv(i,k),deriv(i,ref[i])) for i,k in J])

def jet(C,D,I,J,L):
    h=C.ncols()
    assert h==D.ncols() and C.nrows()==D.nrows()
    assert len(I)==len(J)==len(set(J)) and len(L)==len(set(L))==h
    free=sorted(set(range(h))-set(J))
    T=sel(C,I,J)
    x=solve(T,sel(C,I,free))
    U=sel(C,L,J)
    V=sel(D,L,free)-sel(D,L,J)*x
    M=arb_mat([a+b for a,b in zip(U.tolist(),V.tolist())])
    print("Rang",h,"mineur initial",len(J),T.det().str(7),"mineur normalisé",M.det().str(7))
    if h==42: assert -35<M.det()<-34
    elif h==18: assert Q(175,1000)<M.det()<Q(176,1000)
    else: raise AssertionError()

# Formes hermitiennes entre ancien système et un triangle.
assert len(ext.IP)==m-1
jet(sel(A,range(m),range(m)),B,ext.IP,ext.JP,range(m))
# Doubles différences entre deux copies indépendantes du triangle.
DD=[[] for _ in range(n)]
for i,j in J:
    DD[i].append((diff(Y[i][j],Y[i][ref[i]]),diff(Z[i,j],Z[i,ref[i]])))
c=[]
b=[]
for R in DD:
    for x,dx in R:
        for y,dy in R:
            c.append(flatten([x[i].conjugate()*y[k] for i in tr for k in tr]))
            b.append(flatten([dx[i].conjugate()*y[k]+x[i].conjugate()*dy[k] for i in tr for k in tr]))
assert len(ext.IC)==11
jet(arb_mat(c),arb_mat(b),ext.IC,ext.JC,ext.UC)
print('Listes avec 1, 2, 3 ou 4 maxima locaux après déformation', [sum(len(x)==k for x in DD) for k in range(4)])


O=[]
for i,k in J:
    pr,m1,h,g,z,P,mu=data0[I[i]]
    if not pr%2:continue
    for j in range(1,l):
        dz=[(z[5+(a+j)%l]-z[5+a])*base.d/(P*base.t) for a in range(l-1)]
        O.append(flatten([a.conjugate()*b for a in dz for b in diff(Y[i][k],Y[i][ref[i]])]))
L=arb_mat(O)
ids={3:[32,22,38,33,23,36,39,37,42,30,43,31],
     4:[30,36,35,43,59,54,34,53,57,55,70,56,45,49,47,42,71,46],
     5:[42,50,44,43,56,51,74,45,92,57,79,72,78,75,73,64,62,93,63,58,65,87,60,61]}[l]
assert len(ids)==len(set(ids))==6*(l-1)
dm=sel(L,ids,range(len(ids))).det()
print('Mineur des',len(ids),'colonnes complémentaires',dm.str(8))
assert dm>{3:10**16,4:8*10**24,5:10**34}[l]
