"""Quatre profils, une seule racine. Indices à partir de zéro."""
from boules import *
if not __debug__: raise RuntimeError("Les assertions sont nécessaires.")
from itertools import product,combinations
flint.ctx.prec=2600
t=Q(1,10**14);u=t*t; d=1/(2*t)
# Pentagone après rotation, z=(1,e1,e2,conj e2,conj e1)
profiles=list(product([0,1],repeat=2))
def pent(a,b):
    s=(1-a*a).sqrt();v=(1-b*b).sqrt()
    L=1+2*a+2*b
    c1=2*a+2*(a*b+s*v)+2*b*b-1
    c2=2*b+2*(a*b-s*v)+2*a*a-1
    return L,c1-c2, (1-2*a-2*a*v/s),(-1+2*b-2*b*s/v)
def f(x,r,alpha,C):
    w=(1-4*u*r*r).sqrt()
    p=(x*x*(1+4*u*C)-u*(C+x*x+r*r)*(C+x*x+r*r)).sqrt()
    q=((1+8*w*w).sqrt()-1)/2
    g=3*(3*(q+1)/(2*(q+2))).sqrt()/(q+2)
    f=p+alpha*u*r*r*r*g
    D=(x*(1+4*u*C)-2*u*x*(C+x*x+r*r))/p
    DD=-2*(C+x*x+r*r)/p+alpha*r*g*(3+8*u*r*r/((q+1)*(q+2)))
    return w,p,f,D,DD
def eq(v,output=False):
    B,c,A = v[:3]
    alpha=arb(2).sqrt()+u*A
    C=u*c
    j=3
    h=[]; G=[]; K=[]
    for a,l in profiles:
        z1,z2=v[j:j+2]
        r=v[j+2] if l else arb(0)
        j+=2+l
        x,E,E1,E2=pent(z1,z2)
        w,p,fe,D,DD=f(x,r,alpha,C)
        G+=[B*E1+D,B*E2+D]+([DD] if l else [])
        h.append(B*E+fe)
        K.append((z1,z2,r,w,x,p))
    if output:return K
    return G+[(H-h[0])/u**2 for H in h[1:]]
def run():
    # -(14/3)X^4+2sqrt(2) A X^2-2c=0 en 1 et 3.
    start=[arb(1),arb(21),arb(2).sqrt()*35/3]
    for a,l in profiles:
        start.extend([Q(1,2),Q(1 if a else -1,2)]+([arb(2).sqrt()*(1+2*a)] if l else []))
    z=newton(eq,start)
    ok,V=krawczyk(eq,z,arb('1e-460'))
    assert ok
    print("Inclusion et contraction validées. (B-1)/u, c, A",((V[0]-1)/u).str(10),V[1].str(10),V[2].str(10))
    assert abs(V[0]-1)<7*u and 20<V[1]<22 and 16<V[2]<17
    for (a,l),(z1,z2,r,w,x,p) in zip(profiles,eq(V,True)):
        assert abs(z1-Q(1,2))<20*u and abs(z2-Q(1 if a else -1,2))<20*u
        assert Q(99,100)<x<Q(301,100) and p>Q(9,10) and w>Q(99,100)
        if l: assert Q(14,10)<r/x<Q(145,100) and w<1
        else: assert r==0 and w==1
    return V
def nc(z):return acb(z,(1-z*z).sqrt())
def contact(v):
    B,c,A=v[:3]
    C=u*c
    for ind,(z1,z2,r,w,x,p) in enumerate(eq(v,True)):
        S=acb(t*(C-x*x+r*r)/w,p/w)
        P=d*w+S
        mu=-t*S.real/S.imag
        a,b=nc(z1),nc(z2); e=[acb(1),a,b,b.conjugate(),a.conjugate()]
        if ind%2:
            q=(((1+8*w*w).sqrt()-1)/2).sqrt()
            h=nc(w/q);z0=nc(q)
            z=[h.conjugate()*z0,h*z0,h.conjugate()*z0.conjugate(),h*z0.conjugate()]
        else:z=[acb(1)]*4
        for i,k,g in product(range(5),[-1,1],range(1+3*(ind%2))):
            yield ind,i,k,g,[S*(e[(i+j*k)%5]/x) for j in range(5)]+[z[(j+g)%4] for j in range(4)],P,mu
def comp(a):return [z for r in a for z in [r.real,r.imag]]
def row(z):return [1]+comp([x.conjugate()*y for x,y in combinations(z,2)])
V=run();data=list(contact(V))
data0=[r for r in data if r[3]==0]
assert len(data)==100 and len(data0)==40
