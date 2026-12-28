from curv import *
rowsinv=[data0[i] for i in I]
def inv(z,P,mu):
    dz,dp,dm,R=tangent(z,P,mu)
    ws=sum(z[5:])/4
    dw=sum(dz[5:])/4
    def cc(i,j):
        return z[i].conjugate()*z[j],z[i].conjugate()*dz[j]+dz[i].conjugate()*z[j]
    cyc=[cc(5+i,5+(i+1)%4) for i in range(4)]
    dia=[cc(5+i,7+i) for i in range(2)]
    c0=sum(x for x,y in cyc);c1=sum(y for x,y in cyc)
    d0=sum(x for x,y in dia).real;d1=sum(y for x,y in dia).real
    S0=[arb(1)]+comp([cc(i,j)[0] for i,j in pairs]+[c0]+[ws.conjugate()*x for x in z[:5]])+[d0]
    S1=[arb(0)]+comp([cc(i,j)[1] for i,j in pairs]+[c1]+[dw.conjugate()*x+ws.conjugate()*y for x,y in zip(z[:5],dz[:5])])+[d1]
    if c0.imag>0:
        q=D((d0+2)/4,{0:d1/4})
        ww=D(abs(ws)**2,{0:2*(ws.conjugate()*dw).real})
        T=2*ww-q
        shape=1/((1-q)*(1-q))+T*T/(q*q*(q*q-T*T))
        coeff=D((arb(2).sqrt()+u*V[2])*3*arb(3).sqrt()/(128*t),{0:v[22]})
        M=D(c0.imag,{0:c1.imag})
        val=16/(coeff*M*shape)
        S0+=[val.v];S1+=[val.g[0]]
    else:S0+=[arb(0)];S1+=[arb(0)]
    return S0,S1
B0,B1=map(lambda x:arb_mat(list(x)),zip(*[inv(*e[4:]) for e in rowsinv]))
