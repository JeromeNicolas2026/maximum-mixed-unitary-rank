"""Chain branches in F_1297[δ]/(δ^N).
Conjugate before specialization.
Here i denotes the imaginary unit and r the square root of three.
"""
if not __debug__: raise RuntimeError('Enable assertions.')
from flint import nmod_poly, nmod_mat


from itertools import combinations
import numpy as np
p=1297
i=next(x for x in range(p) if (x*x+1)%p==0)
r=next(x for x in range(p) if (x*x-3)%p==0)
half=pow(2,-1,p)
def P(x): return nmod_poly(x,p)
one=P([1]);zero=P([]);t=P([0,1]);u=t*t
def cut(x):return x.truncate(N)
def inv(x):return x.inverse_series_trunc(N)
def sqrt(x):
    assert x[0]==1
    y=one
    k=1
    while k<N:
        k*=2
        y=((y+x*y.inverse_series_trunc(k))*half).truncate(k)
    return y

def local(rho):
    tau=cut(3*rho*inv(1+rho))
    y2=cut((3-tau)*(1+tau))
    # The chosen square root of (3−τ)(1+τ) specifies the specialization.
    root=next(j for j in range(1,p) if j*j%p==int(y2[0]))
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
T=811
base=[(3, 1, 1), (3, 1, 0), (2, 1, 1), (2, 1, 0), (3, 2, 0), (3, 0, 0), (2, 2, 0), (4, 0, 0), (5, 2, 1)]
init=[680,202,649,531,483,865,0,996]
from orbits import orbit
def sub(poly,x):
    assert x[0]==0
    return poly.compose_mod(x, t**N)
def parameters(params,q,m):
    # The eight analytic parameters are x, c, s, U2,..., U6.
    x,c,s,U2,U3,U4,U5,U6=params
    D=cut(3*U4*pow(5,-1,p))
    A=cut(U3*pow(10,-1,p))
    rho=cut((x-T*half)*inv(m+2*s+q)) if pent==2 else (cut((x-s)*inv(m+T+q+zero)) if pent==1 else cut(x*inv(m+2*s+T+q)))
    w=cut((1+rho)*pow(3,-1,p))
    loc=local(rho)
    tau=loc[0]
    G=cut((1+3*rho+3*rho*rho)*pow(6,-1,p))
    J=cut(9*((1+rho)**5-rho**5)*pow(40,-1,p)+w*tau*(1+tau)*(3*rho+1)**2*pow(8,-1,p))
    def b(nu,lam):
        e=0 if lam==1 else (U6*pow(T,-1,p) if type(lam)==int else cut(U5*inv(s)))
        if pent==nu:
            g=13*pow(24,-1,p)
            j=-611*pow(640,-1,p)
        else:g,j=G,J
        V=cut(-(U2+e)*pow(10,-1,p)-D*g*lam**2-j*lam**4)
        return cut(1+u*(-3*g*lam**2+t*c+u*V))
    area=cut(t*r*sqrt(cut(1+D*u*pow(3,-1,p))))
    return rho,loc,[w,cut(half*s) if pent==1 else cut(w*s),P([T*half%p]) if pent==2 else cut(T*w)]+[rho]*q,[b(0,1),b(1,s),b(2,T)],area,cut(t*c),cut(u*A)

def val(params,q,j,m,n,pre):
    rho,loc,weights,B,area,C,A=pre
    k,l,z=WIN[j]
    s=params[2]
    mult={(0,0):m-k,(0,1):k,(1,0):n-l,(1,1):l,(2,0):1-z,(2,1):z}
    for v in range(q):mult[(3+v,0)]=1
    R={(nu,h):cut((rho+h)*(s if nu==1 else (T if nu==2 else 1))) for nu,h in mult}
    if pent>=0:
        for h in (0,1):R[pent,h]=cut((one+2*h)*weights[pent])
    sq=cut(area*area)
    X=sum(R[key]*c for key,c in mult.items())
    # The sum of arcsin(area R/H) equals arcsin(area X/H).
    for it in range(N//2+2):
        ix=inv(X)
        a=cut((C-X*X)*ix)
        d=sqrt(cut(one-u*a*a))
        fp=cut((one+2*u*(C-X*X))*inv(d)+2*u*A*X)
        H=sqrt(cut(fp*fp+sq*X*X));ih=inv(H)
        vals={};height=cut(X*d+u*A*X*X-half*X*fp)
        Z=one;W=zero
        for key,c in mult.items():
            nu,h=key
            Q=sqrt(cut(H*H-sq*R[key]*R[key]))
            E=zero;x=zero
            if nu<3:
                x=cut(Q*inv(B[nu])-one)
                if pent==nu:L,E=[sub(v,x) for v in O[h][:2]]
                else:L,E,x=state(loc,one+x,h)
                R[key]=cut(weights[nu]*L)
                height+=cut(c*weights[nu]*B[nu]*E)
            height+=cut(half*c*R[key]*Q)
            cos=cut(Q*ih);sinD=cut(R[key]*ih)
            vals[key]=R[key],E,cut(cos+i*area*sinD),cut(cos-i*area*sinD),x
            for z in range(c):
                Z,W=cut(Z*cos-sq*W*sinD),cut(W*cos+Z*sinD)
        newX=cut(H*W)
        if newX==X and it>0:
            if all(cut(v[2]*v[3])==one for v in vals.values()):break
        X=newX
    else:
        raise ArithmeticError("Closure iteration exhausted without convergence")
    assert cut(fp-Z*H)==zero and newX==X
    assert all(cut(v[2]*v[3])==one for v in vals.values())
    start=cut((t*a+i*d)*(fp-i*area*X)*ih)
    end=cut((t*a-i*d)*(fp+i*area*X)*ih)
    assert cut(start*end)==one
    return cut(height),vals,(start,end),X

def main(q,d,m,n,five=-1):
    global N, WIN,O,pent
    pent=five
    O=[orbit(p,i,r,d+6,h) for h in (0,1)] if pent>=0 else []
    WIN=base
    params=[P([z]) for z in init]
    def calc():
        pre=parameters(params,q,m)
        return [val(params,q,j,m,n,pre) for j in range(len(base))]
    def diff(V,k):return [int((v[0]-V[0][0])[k]) for v in V[1:]]
    N=6
    pre=calc()
    assert all(not any(diff(pre,k)) for k in range(5))
    # Degree 5 gives the matrix of differences divided by δ^4.
    J=[]
    for z in params:
        z[1]=1
        J.append(diff(calc(),5))
        z[1]=0
    jac=nmod_mat([[(a-b)%p for a,b in zip(diff(pre,5),row)] for row in J],p).transpose()
    print('Height Jacobian determinant',int(jac.det()),flush=True)
    assert int(jac.det())==823
    corr=jac.inv()
    for k in range(1,d):
        N=k+5
        rhs=diff(calc(),k+4)
        y=corr*nmod_mat(len(params),1,rhs,p)
        for j,z in enumerate(params):z[k]=int(y[j,0])
    N=d+4
    V=calc()
    assert all(v[0]==V[0][0] for v in V)
    N=d
    return params,V
def data(order,h,Vj):
    H,vals,(a,b),X=Vj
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
    I,J,K=[[a for a,x in enumerate(order) if x==v] for v in (0,1,2)]
    return [(j,tuple(int(a in A or a in B or a in C) for a in range(len(order)))) for j,(k,l,z) in enumerate(WIN) for A in combinations(I,k) for B in combinations(J,l) for C in combinations(K,z)]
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
        assert not np.any((M[0][:,cols]-M[0][:,piv]@R[:,cols])%p)
        # Divide only the residual columns by δ.
        M[:-1,:,cols]=(M[1:,:,cols]-np.ascontiguousarray(M[1:,:,piv])@np.ascontiguousarray(R[:,cols]))%p
        M=M[:-1]
    return ranks
