"""Rang 9. Branches initiales, sélection de 33 orbites et variations."""
from base import *
I=[k for k in range(40) if k not in [9,11,15,18,20,32,37]]; pivot=[32]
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
    w=sum(z[5:])/4
    c=sum(z[5+j].conjugate()*z[5+(j+1)%4] for j in range(4))
    c2=(z[5].conjugate()*z[7]+z[6].conjugate()*z[8]).real
    return row(z[:5])+comp([c]+[w.conjugate()*a for a in z[:5]])+[mu*(P.conjugate()*x).real for x in z[:5]]+[c2]
A=arb_mat([old(v) for v in data0])
J=[21,29,14,19,27,9,16,28,8,13,10,30,5,31,3,12,17,4,26,25,23,11,36,37,2,20,18,32,6,24,1,7,33,35]
assert len(I)==33 and I==sorted(I) and pivot==[32]
U=mat(A,I+pivot,J)
assert U.nrows()==U.ncols()==34 and abs(U.det())>0
print("Mineur des hauteurs",U.det().str(7))
Y=U.inv()
V1=arb_mat(39,1)
for i,j in enumerate(J):V1[j,0]=-sum(Y[i,k] for k in range(len(I),34))
h=A*V1;gap=min(-h[i,0].upper() for i in range(40) if i not in I)
print('Perte minimale au premier ordre',gap.str(6))
assert gap>t
v=V1.entries()
a=v[33:38]+[arb(0)]*4
pcoef=[arb(1)]*5+[d/4]*4
pair9=list(combinations(range(9),2))
def co(i,j):
    if i<5 and j<5:
        sign=1 if (j-i) in (1,4) else -1
        e=1+2*pairs.index((i,j))
        return acb(sign*V[0]),acb(v[e],-v[e+1])
    elif i<5 and j>=5:
        e=23+2*i
        return acb(0,Q(1,4)),acb(v[e],v[e+1])/4
    else:
        if j-i==2:return acb(0),acb(v[-1])
        sg=-1 if j-i==1 else 1
        return acb(0,sg*(arb(2).sqrt()+u*V[2])*3*arb(3).sqrt()/(128*t)),acb(v[21],sg*v[22])
hc={p:co(*p) for p in pair9}
def zero(x):
    assert x.contains(0) and abs(x)<arb("1e-250")
def check(z,P,mu):
    W=sum(z[5:])/4
    S=sum(z[:5])
    zero(P-S-d*W)
    zero(abs(P)**2-d*d-u*V[1])
    zero(mu+t*S.real/S.imag)
    assert S.imag>Q(9,10)
    for x in z:zero(abs(x)-1)
    grad=[arb(0)]*9
    h=arb(0)
    for i,j in pair9:
        q=z[i].conjugate()*z[j]
        b,b1=hc[i,j]
        w=((b-2*mu*pcoef[i]*pcoef[j])*q).imag
        grad[i]+=w;grad[j]-=w
        h+=(b*q).real
    for x in grad:zero(x)
    return h
def jet(z,P,mu):
    R=arb_mat(9,9)
    nn=sum(x*y for x,y in zip(a,z))
    G=[mu*(pcoef[i]*(z[i].conjugate()*nn).imag-a[i]*(P.conjugate()*z[i]).imag) for i in range(9)]
    for i,j in pair9:
        q=z[i].conjugate()*z[j]
        b,b1=hc[i,j]
        w=((b-2*mu*pcoef[i]*pcoef[j])*q).real
        R[i,i]-=w;R[j,j]-=w
        R[i,j]+=w;R[j,i]+=w
        xx=(b1*q).imag; G[i]+=xx; G[j]-=xx
    for i in range(8):R[8,i]=R[i,8]=-2*pcoef[i]*(P.conjugate()*z[i]).imag
    R[8,8]=0; G[8]=-(P.conjugate()*nn).real
    assert abs(R.det())>0
    return R,arb_mat([[x] for x in G])
hs=[check(*e[4:]) for e in data]
for h1 in hs:zero(h1-hs[0])
print("100 contraintes, hauteurs et 900 équations angulaires d'origine compatibles")
delta=min(abs(jet(*e[4:])[0].det()).lower() for e in data)
print("Modules des déterminants bordés, minimum minoré par",delta.str(7))
assert delta>0
