"""Rang 10. Branches initiales, sélection, relèvement de dix-neuf colonnes."""
from audit import *
from pivots import *
def mat(A,R,C):
    assert len(set(R))==len(R) and all(0<=i<A.nrows() for i in R)
    assert len(set(C))==len(C) and all(0<=i<A.ncols() for i in C)
    return arb_mat([[A[i,j] for j in C] for i in R])
def hcat(x,y):return arb_mat([r+s for r,s in zip(x.tolist(),y.tolist())])
def projector(A,II,JJ):
    I,J=range(A.nrows()),range(A.ncols())
    nex=[j for j in J if j not in JJ]
    X=mat(A,II,JJ).solve(mat(A,II,nex))
    Y=arb_mat(A.ncols(),len(nex))
    for j,k in enumerate(nex):Y[k,j]=1
    for i,k in enumerate(JJ):
        for j,kj in enumerate(nex):Y[k,j]=-X[i,j]
    return Y

pairs=list(combinations(range(5),2))
def old(datum):
    pro,i,k,g,z,P,mu=datum
    w=sum(z[5:])/5
    c=[sum(z[5+j].conjugate()*z[5+(j+l)%5] for j in range(5)) for l in [1,2]]
    return row(z[:5])+comp(c+[w.conjugate()*a for a in z[:5]])+[mu*(P.conjugate()*x).real for x in z[:5]]
A=arb_mat([old(v) for v in data0])
J=[i+(2 if i>=23 else 0) for i in [21,29,14,19,27,9,16,28,8,13,10,30,5,31,3,12,17,4,26,25,23,11,36,37,2,20,18,32,6,24,1,7,33,35]]
assert len(I)==33 and I==sorted(I) and pivot==[32]
U=mat(A,I+pivot,J)
assert U.nrows()==U.ncols()==34 and Q(393,100)*arb(10)**(-358)<U.det()<Q(394,100)*arb(10)**(-358)
print("Colonnes des hauteurs",J)
print("Mineur des hauteurs",U.det().str(7))
Y=U.inv()
V1=arb_mat(40,1)
for i,j in enumerate(J):V1[j,0]=-sum(Y[i,k] for k in range(len(I),34))
h=A*V1;gap=min(-h[i,0].upper() for i in range(40) if i not in I)
print('Perte minimale au premier ordre',gap.str(6))
assert gap>t
v=V1.entries()
a=v[35:]+[arb(0)]*5
pcoef=[arb(1)]*5+[d/5]*5
pair10=list(combinations(range(10),2))
def co(i,j):
    if i<5 and j<5:
        sign=1 if (j-i) in (1,4) else -1
        e=1+2*pairs.index((i,j))
        return acb(sign*V[0]),acb(v[e],-v[e+1])
    elif i<5 and j>=5:
        e=25+2*i
        return acb(0,Q(1,5)),acb(v[e],v[e+1])/5
    else:
        sg=-1 if j-i in (1,2) else 1
        e=21 if j-i in (1,4) else 23
        sg0=(1 if e==21 else -la)
        return acb(0,sg*sg0*(rt+u*V[2])/(8*E0*t*Q(5,2)**1.5)),acb(v[e],sg*v[e+1])
hc={p:co(*p) for p in pair10}
def zero(x):
    assert x.contains(0) and abs(x)<arb("1e-500"),x.str(12)
def check(z,P,mu):
    W=sum(z[5:])/5
    S=sum(z[:5])
    zero(P-S-d*W)
    zero(abs(P)**2-d*d-u*V[1])
    zero(mu+t*S.real/S.imag)
    assert S.imag>Q(9,10)
    for x in z:zero(abs(x)-1)
    grad=[arb(0)]*10
    h=arb(0)
    for i,j in pair10:
        q=z[i].conjugate()*z[j]
        b,b1=hc[i,j]
        w=((b-2*mu*pcoef[i]*pcoef[j])*q).imag
        grad[i]+=w;grad[j]-=w
        h+=(b*q).real
    for x in grad:zero(x)
    return h
def jet(z,P,mu):
    R=arb_mat(10,10)
    nn=sum(x*y for x,y in zip(a,z))
    G=[mu*(pcoef[i]*(z[i].conjugate()*nn).imag-a[i]*(P.conjugate()*z[i]).imag) for i in range(10)]
    for i,j in pair10:
        q=z[i].conjugate()*z[j]
        b,b1=hc[i,j]
        w=((b-2*mu*pcoef[i]*pcoef[j])*q).real
        R[i,i]-=w;R[j,j]-=w
        R[i,j]+=w;R[j,i]+=w
        xx=(b1*q).imag; G[i]+=xx; G[j]-=xx
    for i in range(9):R[9,i]=R[i,9]=-2*pcoef[i]*(P.conjugate()*z[i]).imag
    R[9,9]=0; G[9]=-(P.conjugate()*nn).real
    assert abs(R.det())>0
    return R,arb_mat([[x] for x in G])
hs=[check(*e[4:]) for e in data]
for h1 in hs:zero(h1-hs[0])
print("120 contraintes, hauteurs et 1200 équations angulaires d'origine compatibles")
delta=min(abs(jet(*e[4:])[0].det()).lower() for e in data)
print("Modules des déterminants bordés, minimum minoré par",delta.str(7))
assert delta>10**23
def variation(z,P,mu):
    R,G=jet(z,P,mu)
    vel=(-R.solve(G)).entries()
    vel[9]=arb(0)
    return [arb(0)]+comp([acb(0,vel[j]-vel[i])*(z[i].conjugate()*z[j]) for i,j in pair10])

ds=[e[4:] for e in data if next(k for k,f in enumerate(data0) if e[:3]==f[:3]) in I]
F=arb_mat([row(z) for z,P,mu in ds])
B=arb_mat([variation(*z) for z in ds])

assert len(ds)==93 and len(I0)==len(J0)==70 and len(I1)==len(J1)==89
test=mat(F,I0,J0).det()
print("Mineur initial, ordre 70",test.str(8))
assert -Q(256,100)*arb(10)**(-648)<test<-Q(255,100)*arb(10)**(-648)
T=projector(F,I0,J0)
L=hcat(mat(F,range(len(ds)),J0),B*T)
out=mat(L,I1,J1).det()
print("Mineur normalisé, ordre 89",out.str(8))
assert Q(444,100)*arb(10)**(-632)<out<Q(445,100)*arb(10)**(-632)
