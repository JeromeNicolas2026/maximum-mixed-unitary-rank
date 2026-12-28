"""Recalcul par décalages angulaires exacts, sans coefficients de la hessienne."""
from verifier import *
rot=acb(0,1)
alpha=arb(2).sqrt()+u*V[2]
def triple(z,mu):
    x=z[:5]
    y=z[5:]
    S=sum(x)
    W=sum(y)/5
    P=S+d*W
    phi=sum(y[k].conjugate()*y[(k+1)%5] for k in range(5))
    phi2=sum(y[k].conjugate()*y[(k+2)%5] for k in range(5))
    h=V[0]*sum((x[k].conjugate()*(x[(k+1)%5]-x[(k+2)%5])).real for k in range(5))
    h+=(W.conjugate()*S).imag+(phi.imag-la*phi2.imag)*alpha/(8*E0*t*(Q(5,2).sqrt())**3)
    g=P.real*P.real+P.imag*P.imag-d*d-u*V[1]
    D=v[0]
    for k,(i,j) in enumerate(pairs):
        q=x[i].conjugate()*x[j]
        D+=q.real*v[1+2*k]+q.imag*v[2+2*k]
    D+=v[21]*phi.real+v[22]*phi.imag+v[23]*phi2.real+v[24]*phi2.imag
    for i in range(5):
        jj=W.conjugate()*x[i]
        D+=v[25+2*i]*jj.real+v[26+2*i]*jj.imag
    c=(P.conjugate()*sum(v[35+i]*x[i] for i in range(5))).real
    return h-mu*g,g,D+mu*c,-c
def alter(z,i,j=1):
    y=z.copy()
    y[i]*=rot**j
    return y
def alt(z,mu):
    H,g,G,c=triple(z,mu)
    zero(g)
    R=arb_mat(10,10)
    A=arb_mat(10,1)
    A[9,0]=-c
    for i in range(9):
        a,b=[triple(alter(z,i,j),mu) for j in (1,3)]
        zero((a[0]-b[0])/2)
        R[i,9]=R[9,i]=(a[1]-b[1])/2
        R[i,i]=(a[0]+b[0])/2-H
        A[i,0]=(b[2]-a[2])/2
        for j in range(i):
            R[i,j]=R[j,i]=sum(s*h*triple(alter(alter(z,i,s),j,h),mu)[0] for s in (-1,1) for h in (-1,1))/4
    vel=R.solve(A).entries()[:9]
    drow=[arb(0)]*91
    for i in range(9):
        b1,b2=[row(alter(z,i,j)) for j in (1,3)]
        for j in range(91):
            drow[j]+=vel[i]*(b1[j]-b2[j])/2
    return drow
D1=arb_mat([alt(z,mu) for z,P,mu in ds])
for x in (D1-B).entries():
    assert x.contains(0) and abs(x)<arb('1e-250')
W1=hcat(mat(F,range(len(ds)),J0),D1*T)
det=mat(W1,I1,J1).det()
print('Dérivées par quarts de tour. Mineur d’ordre 89',det.str(8))
assert Q(444,100)*arb(10)**(-632)<det<Q(445,100)*arb(10)**(-632)

