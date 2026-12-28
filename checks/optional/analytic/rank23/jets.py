"""Chain branches in F_1009[t]/(t^N).
Conjugate before specialization.
Here i denotes the imaginary unit and r the square root of three.
"""
if not __debug__: raise RuntimeError('Enable assertions.')
from flint import nmod_poly, nmod_mat


from itertools import combinations
import numpy as np
p=1009
i=next(x for x in range(p) if (x*x+1)%p==0)
r=next(x for x in range(p) if (x*x-3)%p==0)
half=pow(2,-1,p)
def P(x): return nmod_poly(x,p)
one=P([1]);zero=P([]);t=P([0,1]);u=t*t
def cut(x):return x.truncate(N)
def inv(x):
    assert x[0]
    return x.inverse_series_trunc(N)
def sqrt(x):
    assert x[0]==1
    y=one
    k=1
    while k<N:
        k*=2
        y=((y+x*y.inverse_series_trunc(k))*half).truncate(k)
    return y

def local(rho,root):
    tau=cut(3*rho*inv(1+rho))
    y2=cut((3-tau)*(1+tau))
    # The chosen square root of (3−τ)(1+τ) specifies the specialization.
    y=cut(root*sqrt(cut(y2*pow(root**2,-1,p))))
    A=cut((1-tau)*inv(2*tau))
    B=cut(y*inv(2*tau))
    v=cut((tau-1+i*y)*half)
    return tau,A,B,v

def state(loc,h,high):
    tau,A,B,v=loc
    # Uniform state or local root from Newton iteration in the angle.
    if high:return 3*one,3*A,one
    k=1
    while True:
        w=inv(v)
        c=cut((v+w)*half);s=cut((v-w)*(-i*half))
        c2=cut(c*c-s*s);s2=cut(2*c*s)
        g=cut(-A*(s+s2)+B*(c-c2)-h*s)
        if g==zero:break
        gp=cut(-A*(c+2*c2)+B*(2*s2-s)-h*c)
        v=cut(v-i*v*g*inv(gp))
        k*=2
        assert k<=2*N
    return one+2*c,cut(A*(2*c+c2)+B*(2*s-s2)),v
def div(n,d):return n*pow(d,-1,p)%p
R2=439
R3=149
assert all(p%q for q in range(2,32))
assert R2**2%p==2 and R3**2%p==3
# Coefficients of P in descending order of degree.
P2=(-5*R2+div(14*R3,3))%p
P1=(40*R2-34*R3)%p
P0=(div(184*R3,3)-75*R2)%p
assert (P2,P1,P0)==(182,386,766)
a0=div(1,P2)
A=div(a0*a0,2)
T0=(1-div(P1*a0,2))%p
C0=(1+(-P1+P0)*a0)%p
B0=div(-25*A,3)
E0=div(68*A,3)
WIN=[(1,0),(2,0),(3,0),(4,0),(4,1),(1,1),(2,1),(3,1)]
def parameters(params):
    a,B,E,T,C,z,v=params
    area=cut(R3*a*t)
    lam=[one,one+u*z]
    rho=[one*div(1,8),one*div(1,4)]
    w=[cut(lam[j]*(one+rho[j])*div(1,3)) for j in (0,1)]
    loc=[local(rho[0],div(4*R2,3)),local(rho[1],div(4*R2*R3,5))]
    coef=[]
    for j in [0,1]:
        G=cut((1+3*rho[j]+3*rho[j]**2)*div(1,6))
        coef.append(cut(one-area**2*lam[j]**2*G-u*(E-2*C-2*T*T)+j*u**2*v))
    return lam,rho,w,loc,coef,area
def val(params,j,pre):
    a,B,E,T,C,z,v=params
    lam,rho,w,loc,coef,area=pre
    k,l=j if isinstance(j,tuple) else WIN[j]
    mult={(0,0):6-k,(0,1):k,(1,0):1-l,(1,1):l}
    R={(nu,h):cut((rho[nu]+h)*lam[nu]) for nu,h in mult}
    sq=cut(area*area)
    X=sum(R[key]*c for key,c in mult.items())
    for it in range(N+3):
        ix=inv(X)
        if k+l in (1,2):
            J=sqrt(cut((1+4*u*C)*inv(1+4*u*T*T)))
            q=cut(C+X*X-2*T*X*J)
            R0=sqrt(cut(1+4*u*q))
            im=cut(X*J*inv(R0))
            fp=cut(J*(1+4*u*T*T)+2*u*B*X)
        else:
            q=zero
            R0=one
            d=sqrt(cut(1-u*(C-X*X)**2*ix**2))
            im=cut(X*d)
            fp=cut((one+2*u*(C-X*X))*inv(d)+2*u*(B+2*T)*X)
        re=cut(t*(C-X*X-q)*inv(R0))
        f=cut(im*R0-2*u*T*q+u*(B+2*T)*X*X)
        H=sqrt(cut(fp*fp+sq*X*X));ih=inv(H)
        vals={};height=cut(f-half*X*fp)
        Z=one;W=zero
        for key,c in mult.items():
            nu,h=key
            Q=sqrt(cut(H*H-sq*R[key]*R[key]))
            L,E1,x=state(loc[nu],cut(Q*inv(coef[nu])),h)
            R[key]=cut(w[nu]*L)
            height+=cut(c*w[nu]*coef[nu]*E1)
            height+=cut(half*c*R[key]*Q)
            cos=cut(Q*ih);sinD=cut(R[key]*ih)
            vals[key]=R[key],E1,cut(cos+i*area*sinD),cut(cos-i*area*sinD),x
            for _ in range(c):
                Z,W=cut(Z*cos-sq*W*sinD),cut(W*cos+Z*sinD)
        newX=cut(H*W)
        if newX==X and it>0:
            if all(cut(v[2]*v[3])==one for v in vals.values()):break
        X=newX
    else:
        raise ArithmeticError("Closure iteration exhausted without convergence")
    assert cut(fp-Z*H)==zero and newX==X
    assert all(cut(v[2]*v[3])==one for v in vals.values())
    start=cut((re+i*im)*ix*(fp-i*area*X)*ih)
    end=cut((re-i*im)*ix*(fp+i*area*X)*ih)
    assert cut(start*end)==one
    return cut(height),vals,(start,end),X,q,R0
def main(d):
    global N
    params=[P([z]) for z in [a0,B0,E0,T0,C0,0,0]]
    def calc():
        pre=parameters(params)
        return [val(params,j,pre) for j in range(len(WIN))]
    def diff(V,k):
        v=[w[0] for w in V]
        return [int((v[j]-v[0])[k+2]) for j in range(1,5)]+[int((v[j+4]-v[j])[k+4]) for j in [1,2,3]]
    N=6
    pre=calc()
    def jacobian(k):
        J=[]
        for z in params:
            z[k]=(int(z[k])+1)%p
            J.append(diff(calc(),k))
            z[k]=(int(z[k])-1)%p
        return nmod_mat([[(a-b)%p for a,b in zip(row,diff(pre,k))] for row in J],p).transpose()
    print('Differences at the initial point for z=v=0',diff(pre,0),flush=True)
    j=jacobian(1)
    corr=nmod_mat([[int(j[k,l]) for l in [5,6]] for k in [4,5]],p).inv()
    y=-corr*nmod_mat(2,1,diff(pre,0)[4:6],p)
    params[5][0]=int(y[0,0]);params[6][0]=int(y[1,0])
    pre=calc()
    print('initial parameters',[int(z[0]) for z in params],diff(pre,0),flush=True)
    jac=jacobian(1)
    print('Height Jacobian determinant',int(jac.det()),flush=True)
    assert int(jac.det())==462
    corr=jac.inv()
    assert not any(diff(pre,0))
    for k in range(1,d):
        N=k+5
        rhs=diff(calc(),k)
        if not any(rhs):continue
        y=-corr*nmod_mat(7,1,rhs,p)
        for j,z in enumerate(params):z[k]=int(y[j,0])
    N=d+4
    V=calc()
    assert all(v[0].truncate(d+2)==V[0][0].truncate(d+2) for v in V)
    assert all(V[j][0]==V[j+4][0] for j in [1,2,3])
    pre=parameters(params)
    for ks in [(0,1),(5,0)]:
        delta=val(params,ks,pre)[0]-V[0][0]
        assert not delta.truncate(4) and int(delta[4])=={(0,1):734,(5,0):853}[ks]
        print('Competing profile',ks,'fourth-order coefficient',delta[4])

    N=d
    return params,V
def data(order,h,Vj):
    H,vals,(a,b),X,_,_=Vj
    L=[];B=[];U=[];T=[]
    for key in zip(order,h):
        R,E,c,d,x=vals[key]
        y,z=cut(a*c),cut(b*d)
        L.append(cut(y*R));B.append(cut(z*R))
        U.append(y);T.append(z)
        a,b=cut(y*c),cut(z*d)
    assert cut(sum(L)*sum(B)-X*X)==zero
    return L,B,U,T
def words(order):
    I,J=[[a for a,x in enumerate(order) if x==v] for v in (0,1)]
    return [(j,tuple(int(a in A or a in B) for a in range(len(order)))) for j,(k,l) in enumerate(WIN) for A in combinations(I,k) for B in combinations(J,l)]
def rank(rows,d,target):
    # Column operations over the field of Laurent series.
    h,w=len(rows),len(rows[0])
    assert w*p*p+p<2**63 and all(len(row)==w for row in rows)
    M=np.zeros((h*w,d),dtype=np.int64)
    for j,row in enumerate(rows):
        for k,z in enumerate(row):
            l=len(z.truncate(d))
            M[j*w+k,:l]=list(map(int,z.truncate(l).coeffs()))
    M=M.reshape(h,w,d).transpose(2,0,1).copy()
    ranks=[]
    for k in range(d):
        Z,rr=nmod_mat(M[0].tolist(),p).rref()
        ranks.append(rr)
        if rr>=target or k==d-1:break
        if not rr:
            M=M[1:];continue
        R=np.array([[int(Z[a,b]) for b in range(w)] for a in range(rr)],dtype=np.int64)
        piv=(R!=0).argmax(axis=1)
        cols=np.setdiff1d(np.arange(w),piv)
        # Divide only the residual columns by t.
        assert not np.any((M[0][:,cols]-M[0][:,piv]@R[:,cols])%p)
        M[:-1,:,cols]=(M[1:,:,cols]-np.ascontiguousarray(M[1:,:,piv])@np.ascontiguousarray(R[:,cols]))%p
        M=M[:-1]
    return ranks
