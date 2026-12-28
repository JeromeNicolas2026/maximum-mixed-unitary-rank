from p1 import *
KK=I
DD=[k for k in KK if data0[k][0]%2]
ds=[(k,)+e[3:] for k in DD for e in data if e[:3]==data0[k][:3]]
assert len(ds)==60
def tangent(z,P,mu):
    R,G=jet(z,P,mu)
    vel=(-R.solve(G)).entries()
    th=vel[:8]+[arb(0)]
    dz=[acb(0,g)*x for g,x in zip(th,z)]
    dp=sum(x*w-j*y/2 for x,w,j,y in zip(pcoef,dz,a,z))
    dm=-vel[8]
    return dz,dp,dm,R
ts=[tangent(*e[2:]) for e in ds]
def ev(z,P,mu,dz,dp,dm,R):
    def cc(i,j):
        return z[i].conjugate()*z[j],z[i].conjugate()*dz[j]+dz[i].conjugate()*z[j]
    def delta(A):return [x-A[-1] for x in A[:-1]]
    Z=[];D=[]
    for i in range(5):
        h=[cc(i,j) for j in range(5,9)]
        Z+=comp(delta([x for x,y in h]))
        D+=comp(delta([y for x,y in h]))
    h=[cc(5+i,5+(i+1)%4) for i in range(4)]
    Z+=comp(delta([x for x,y in h]))
    D+=comp(delta([y for x,y in h]))
    h=[cc(5,7),cc(6,8)]
    Z+=[x.imag for x,y in h]
    D+=[y.imag for x,y in h]
    return Z,D
def differences(M):
    return arb_mat([[M[i,k]-M[i-i%4,k] for k in range(M.ncols())] for i in range(M.nrows()) if i%4])
Q0,Q1=map(lambda x:arb_mat(list(x)),zip(*[ev(*e[2:],*f) for e,f in zip(ds,ts)]))
A0=differences(Q0); A1=differences(Q1)
