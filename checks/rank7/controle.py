"""Autre premier. Recalcul direct des dérivées par quarts de tour."""
import verifier as v
from verifier import S,C,tpow
v.p=100057
v.images=[41372,41664,1713]
initial=v.derivees
def equal(r,n):
    for i in range(n+1):v.check(r[i])
def direct(U,datum,vel):
    H,G=initial(U,datum,vel)
    typ,x,P,mu=datum
    m,l=U[:2]
    t=tpow(1);B=1+4*t+t*t*m
    def rotate(i,a,j=None,b=1):
        z=x.copy()
        for k,r in [(i,a),(j,b)]:
            if k is None:continue
            y=z[k]
            if r==2: z[k]=C(-y.r,-y.i)
            else:z[k]=C(-r*y.i,r*y.r)
        return z
    def common(z):
        W=sum(z[:5],C(0))
        P=z[5]+(W-z[6])*v.c
        E=sum((z[i].conj()*(z[(i+1)%5]-z[(i+2)%5])).r for i in range(5))
        L=(W*z[6].conj()).r
        H=B*E+L+t*(W*W.conj()).r+t*t*l*(z[5]*z[6].conj()).r
        g=(P*P.conj()).r-1
        return H-mu*g,g
    def obj(z):return common(z)[0]
    def var(z):
        W=sum(z[:5],C(0));P=z[5]+(W-z[6])*v.c
        N=sum((z[k]*C(vel[43+2*k],-vel[44+2*k]) for k in range(7)),C(0))
        D=vel[0]+sum((z[i].conj()*z[j]*C(vel[1+2*k],-vel[2+2*k])).r for k,(i,j) in enumerate(v.pairs))
        d=(P.conj()*N).r
        return D+mu*d,-d
    value,g=common(x)
    equal(g,7);equal(value-(5*B+1+t+t*t*l),7)
    equal(var(x)[1]-G[6],5)
    for i in range(6):
        pos,neg=rotate(i,1),rotate(i,-1)
        hp,gp=common(pos);hn,gn=common(neg)
        equal(hp-hn,7)
        equal(gp-gn-H[i][6]*2,7)
        equal(gp-gn-H[6][i]*2,7)
        equal(obj(rotate(i,2))-value-H[i][i]*2,7)
        equal(var(pos)[0]-var(neg)[0]-G[i]*2,5)
        for j in range(i):
            q=sum(a*b*obj(rotate(i,a,j,b)) for a in [-1,1] for b in [-1,1])
            equal(q-4*H[i][j],7)
            equal(q-4*H[j][i],7)
    return H,G
v.derivees=direct
print('Second premier',v.p)
v.modular()
print('Dérivées par quarts de tour compatibles sur toutes les branches.')
