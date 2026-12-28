"""Quatre profils, une seule racine. Indices à partir de zéro."""
from boules import *
if not __debug__: raise RuntimeError("Les assertions sont nécessaires.")
from itertools import product,combinations
flint.ctx.prec=4000
t=Q(1,10**14);u=t*t; d=1/(2*t)
# Pentagone après rotation, z=(1,e1,e2,conj e2,conj e1)
profiles=list(product([0,1],repeat=2))
def pent(a,b):
    s=(1-a*a).sqrt();v=(1-b*b).sqrt()
    L=1+2*a+2*b
    c1=2*a+2*(a*b+s*v)+2*b*b-1
    c2=2*b+2*(a*b-s*v)+2*a*a-1
    return L,c1-c2, (1-2*a-2*a*v/s),(-1+2*b-2*b*s/v)
rt=Q(2).sqrt()
v0=Q(1,4);la=Q(75,23)
Ex0=(1-la)*v0*v0+la;Ey0=(1+la-v0*v0)*v0
E0=(Ex0+Ey0)/(1+v0*v0)**1.5
g1=Q(3,2)-Q(5,4)/(1+v0*v0)*(Ex0+v0*v0*Ey0)/(Ex0+Ey0)
def ref(r,v):
    w=(1-4*u*r*r).sqrt()
    D1=1+v*v
    e1=(1-la)*v*v+la
    e2=(1+la-v*v)*v
    s=5*u*r*r/((1+w)*D1)
    f1=(1-s).sqrt();f2=(1-v*v*s).sqrt()
    K1=(2/(1+w)/D1).sqrt()
    K=K1*K1*K1/E0
    E=e1*f1+e2*f2
    Es=-e1/(2*f1)-e2*v*v/(2*f2)
    Ev=2*(1-la)*v*f1+(1+la-3*v*v)*f2-e2*v*s/f2
    Qv=Ev-3*v*E/D1-Es*2*v*s/D1
    Qr=(3*E/2+Es*s)*(1+w)/w
    return K*E,K*Qr,Qv,s
def f(x,r,alpha,C,v):
    w=(1-4*u*r*r).sqrt()
    p=(x*x*(1+4*u*C)-u*(C+x*x+r*r)*(C+x*x+r*r)).sqrt()
    G,Gr,Qv,s=ref(r,v)
    f=p+alpha*u*r*r*r*G
    D=(x*(1+4*u*C)-2*u*x*(C+x*x+r*r))/p
    DD=-2*(C+x*x+r*r)/p+alpha*r*Gr
    return w,p,f,D,DD,Qv,s
def eq(v,output=False):
    B,c,A = v[:3]
    alpha=arb(2).sqrt()+u*A
    C=u*c
    j=3
    h=[]; G=[]; K=[]
    for a,l in profiles:
        z1,z2=v[j:j+2]
        r=v[j+2] if l else arb(0)
        vv=v[j+3] if l else v0
        j+=2+2*l
        x,E,E1,E2=pent(z1,z2)
        w,p,fe,D,DD,Qv,s=f(x,r,alpha,C,vv)
        G+=[B*E1+D,B*E2+D]+([DD,Qv] if l else [])
        h.append(B*E+fe)
        K.append((z1,z2,r,w,x,p,s,vv))
    if output:return K
    return G+[(H-h[0])/u**2 for H in h[1:]]
def run():
    # -(10-8*g1) X^4+2sqrt(2) A X^2-2c=0 en 1 et 3.
    start=[arb(1),(10-8*g1)*Q(9,2),(10-8*g1)*Q(5,2)*rt]
    for a,l in profiles:
        start.extend([Q(1,2),Q(1 if a else -1,2)]+([arb(2).sqrt()*(1+2*a),v0] if l else []))
    z=newton(eq,start)
    ok,V=krawczyk(eq,z,arb('1e-930'))
    assert ok
    print("Inclusion et contraction validées. (B-1)/u, c, A :",((V[0]-1)/u).str(10),V[1].str(10),V[2].str(10))
    assert abs(V[0]-1)<7*u and 23<V[1]<24 and 18<V[2]<19
    for (a,l),(z1,z2,r,w,x,p,s,vv) in zip(profiles,eq(V,True)):
        assert abs(z1-Q(1,2))<20*u and abs(z2-Q(1 if a else -1,2))<20*u
        assert Q(99,100)<x<Q(301,100) and p>Q(9,10) and w>Q(99,100)
        if l: assert Q(14,10)<r/x<Q(145,100) and w<1 and Q(249,1000)<vv<Q(251,1000)
        else: assert r==0 and w==1
    return V
def nc(z):return acb(z,(1-z*z).sqrt())
def contact(v):
    B,c,A=v[:3]
    C=u*c
    for ind,(z1,z2,r,w,x,p,s,vv) in enumerate(eq(v,True)):
        S=acb(t*(C-x*x+r*r)/w,p/w)
        P=d*w+S
        mu=-t*S.real/S.imag
        a,b=nc(z1),nc(z2); e=[acb(1),a,b,b.conjugate(),a.conjugate()]
        p1=nc(1-2*s) if ind%2 else acb(1)
        p2=nc(1-2*s*vv**2) if ind%2 else acb(1)
        z=[acb(1),p1,p2.conjugate(),p2,p1.conjugate()]
        for i,k,g in product(range(5),[-1,1],range(1+4*(ind%2))):
            yield ind,i,k,g,[S*(e[(i+j*k)%5]/x) for j in range(5)]+[z[(j+g)%5] for j in range(5)],P,mu
def comp(a):return [z for r in a for z in [r.real,r.imag]]
def row(z):return [1]+comp([x.conjugate()*y for x,y in combinations(z,2)])
V=run();data=list(contact(V))
data0=[r for r in data if r[3]==0]
assert len(data)==120 and len(data0)==40
