from base import *
alpha=rt+u*V[2]
def interval(lo,hi):
    return arb((lo+hi)/2,(hi-lo)/2)
def pent(w,v):
    D1=1+v*v
    e1=(1-la)*v*v+la
    e2=(1+la-v*v)*v
    s=5*(1-w)/(4*D1)
    f1=(1-s).sqrt();f2=(1-v*v*s).sqrt()
    K1=(2/(1+w)/D1).sqrt()
    K=K1*K1*K1/E0
    E=e1*f1+e2*f2
    Es=-e1/(2*f1)-e2*v*v/(2*f2)
    Ev=2*(1-la)*v*f1+(1+la-3*v*v)*f2-e2*v*s/f2
    Qv=D1*Ev-3*v*E-Es*2*v*s
    Qr=(3*E/2+Es*s)*(1+w)/w
    return K*E,alpha*K*Qr,Qv
def bounds():
    w=interval(Q(9999,10000),Q(1))
    for j in range(60):
        v=D(interval(Q(j,100),Q(j+1,100)),{0:arb(1)})
        assert pent(w,v)[2].g[0]<-10
    assert pent(w,Q(249,1000))[2]>0
    assert pent(w,Q(251,1000))[2]<0
    v=interval(Q(249,1000),Q(251,1000))
    assert alpha*pent(w,v)[0]<Q(142,100)
    w1=D(interval(Q(10**22-1,10**22),Q(1)),{1:arb(1)})
    assert pent(w1,Q(2499999999999,10**13))[2].v>0
    assert pent(w1,Q(2500000000001,10**13))[2].v<0
    v1=D(interval(Q(2499999999999,10**13),Q(2500000000001,10**13)),{0:arb(1)})
    G,Mv,Qv=pent(w1,v1)
    assert abs(Mv.v-3*rt)<Q(1,10**10)
    assert abs(Mv.g[1]-Mv.g[0]*Qv.g[1]/Qv.g[0])<20
    print("Bornes du pentagone validées.")
bounds()
