"""Recalcul par décalages angulaires exacts, sans coefficients de la hessienne."""
from verifier import *
rot=acb(0,1)
alpha=arb(2).sqrt()+u*V[2]
def triple(z,mu):
    x=z[:5]
    y=z[5:]
    S=sum(x)
    W=sum(y)/3
    P=S+d*W
    phi=sum(y[k].conjugate()*y[(k+1)%3] for k in range(3))
    h=V[0]*sum((x[k].conjugate()*(x[(k+1)%5]-x[(k+2)%5])).real for k in range(5))
    h+=(W.conjugate()*S).imag+phi.imag*alpha/(6*arb(6).sqrt()*t)
    g=P.real*P.real+P.imag*P.imag-d*d-u*V[1]
    D=v[0]
    for k,(i,j) in enumerate(pairs):
        q=x[i].conjugate()*x[j]
        D+=q.real*v[1+2*k]+q.imag*v[2+2*k]
    D+=v[21]*phi.real+v[22]*phi.imag
    for i in range(5):
        jj=W.conjugate()*x[i]
        D+=v[23+2*i]*jj.real+v[24+2*i]*jj.imag
    c=(P.conjugate()*sum(v[33+i]*x[i] for i in range(5))).real
    return h-mu*g,g,D+mu*c,-c
def alter(z,i,j=1):
    y=z.copy()
    y[i]*=rot**j
    return y
def alt(z,mu):
    H,g,G,c=triple(z,mu)
    zero(g)
    R=arb_mat(8,8)
    A=arb_mat(8,1)
    A[7,0]=-c
    for i in range(7):
        a,b=[triple(alter(z,i,j),mu) for j in (1,3)]
        zero((a[0]-b[0])/2)
        R[i,7]=R[7,i]=(a[1]-b[1])/2
        R[i,i]=(a[0]+b[0])/2-H
        A[i,0]=(b[2]-a[2])/2
        for j in range(i):
            R[i,j]=R[j,i]=sum(s*h*triple(alter(alter(z,i,s),j,h),mu)[0] for s in (-1,1) for h in (-1,1))/4
    vel=R.solve(A).entries()[:7]
    drow=[arb(0)]*57
    for i in range(7):
        b1,b2=[row(alter(z,i,j)) for j in (1,3)]
        for j in range(57):
            drow[j]+=vel[i]*(b1[j]-b2[j])/2
    return drow
D1=arb_mat([alt(z,mu) for z,P,mu in ds])
for x in (D1-B).entries():
    assert x.contains(0) and abs(x)<arb('1e-250')
W1=hcat(mat(F,range(len(ds)),J0),D1*T)
det=mat(W1,I1,J1).det()
print('Dérivées par quarts de tour. Mineur d’ordre 55',det.str(8))
assert Q(454,100)*arb(10)**(-966)<det<Q(455,100)*arb(10)**(-966)

# Même opération pour le petit problème sans contrainte.
import extension as ext
def fvalue(i,y):
    cycle=sum(y[j].conjugate()*y[(j+1)%3] for j in range(3))
    h=cycle.real/2+arb(15).sqrt()*cycle.imag/2+(ext.H[i].conjugate()*sum(y)).real
    dval=sum(x*y for x,y in zip(ext.values(i,y),ext.v))
    return h,dval
for i,k in ext.hs:
    z=ext.Y[i][k]
    H,D=fvalue(i,z)
    zero2=lambda x: x.contains(0) and abs(x)<arb('1e-60')
    assert zero2(H-fvalue(i,ext.Y[i][0])[0])
    R=arb_mat(3,3)
    G=arb_mat(3,1)
    for j in range(3):
        a,b=[fvalue(i,alter(z,j,p)) for p in (1,3)]
        assert zero2(a[0]-b[0])
        R[j,j]=(a[0]+b[0])/2-H
        G[j,0]=(b[1]-a[1])/2
        for l in range(j):
            R[j,l]=R[l,j]=sum(s*h*fvalue(i,alter(alter(z,j,s),l,h))[0] for s in (-1,1) for h in (-1,1))/4
    vel=R.solve(G).entries()
    assert all(zero2(q) for q in (R-ext.hs[i,k]).entries())
    assert all(zero2(rot*z[j]*vel[j]-ext.Z[i,k][j]) for j in range(3))
print('Les 106 hessiennes et vitesses locales sont compatibles avec les quarts de tour.')
