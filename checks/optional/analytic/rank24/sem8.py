"""Semicircle with eight triangles. Formal series over F_1153.
Use h to solve the height equations and t to check the original phases.
Conjugate before reducing.
"""
if not __debug__: raise RuntimeError('Enable Python assertions.')
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from itertools import combinations
from flint import nmod_poly,nmod_mat
import numpy as np
p=1153
assert all(p%q for q in range(2,35))
def div(n,d):return n*pow(d,-1,p)%p

q=next(w for w in range(2,p) if pow(w,16,p)==p-1)
i=pow(q,8,p)
a0=div(q-pow(q,-1,p),2*i)
b0=div(q+pow(q,-1,p),2)
R=(pow(q,4,p)+pow(q,-4,p))%p
assert R*R%p==2
assert (a0,b0,i,R,q)==(754,831,1013,955,194)
assert (a0*a0+b0*b0)%p==1 and i*i%p==p-1
print('Specialization of a0, b0, i, square root of two, primitive root',a0,b0,i,R,q)
alpha=div(a0,3*b0)
k3=div(alpha**3,6)
half=div(1,2)
def P(x): return nmod_poly(x,p)
one=P([1]);zero=P([]);h=P([0,1]);h2=h*h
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
def parameters(params):
    chi,e,u,v=params
    s=cut(chi*chi)
    d=cut(alpha*(e+m+n*s))
    a=cut(a0+h*d*div(b0,8))
    b=cut(b0*sqrt(cut((1-a*a)*div(1,b0*b0))))
    K=cut(a*inv(b)*div(1,18))
    G=cut((a*inv(b))**3*div(1,162)-K*div(1,12))
    loc=[]
    for w,U in [(one,u),(chi,v)]:
        Z=cut(w*w)
        C=cut(K*Z*div(1,3))
        V=cut((G*Z**3+k3*U)*inv(3*Z))
        A=cut(-a*b*div(1,9)+h*C+h2*V)
        B=cut(2*K*w)
        loc.append((w,A,B,inv(cut(K*w))))
    return a,b,K,loc
def val(pre,k,l):
    a,b,K,loc=pre
    z=[loc[0][0],loc[1][0]]
    u=zero
    mult={(0,0):m-k,(0,1):k,(1,0):n-l,(1,1):l}
    # Simultaneous iteration for stationarity of the two D letters
    # and closure of the polygon. Computing an auxiliary branch
    # also works when its multiplicity is zero.
    for _ in range(3*N+12):
        H2=cut(1+u*u)
        vals={}
        Y=zero
        X=one;W=zero
        z1=[]
        for (nu,hig),mult1 in mult.items():
            w,A,B,iw=loc[nu]
            r=zero if hig else z[nu]
            Z=cut(r*r)
            y=cut(3-h*Z)
            L=cut(a*y*div(1,3))
            Q=cut(sqrt(cut((H2-L*L)*div(1,b0*b0)))*b0)
            s0=sqrt(cut(1-h*Z*div(1,4)))
            r1=cut((y*y-3)*half)
            r2=cut(r**3*s0)
            E=cut(A*r1+h2*B*r2)
            if not hig:
                F=cut(A*(h*Z-3)-a*Q*div(1,3))
                assert not F[0]
                G=cut(F.right_shift(1)+B*(3*half*r*s0-h*r**3*inv(s0)*div(1,8)))
                z1.append(cut(r+G*iw))
            Y+=mult1*cut(E+half*L*Q)
            vals[nu,hig]=L,Q,r,s0,E,r1,r2
            for _ in range(mult1):X,W=cut(X*Q-W*L),cut(W*Q+X*L)
        ih=inv(cut(H2**3*sqrt(H2)))
        u1=cut(X*ih)
        if u1==u and all(cut(a-b).truncate(N-1)==zero for a,b in zip(z,z1)):
            assert cut(W*ih)==one
            return cut(Y-half*u),vals,u
        z,u=z1,u1
    assert False
def solve(d):
    global N
    N=d+4
    params=[one*chi0,one*e0,one*U0,one*V0]
    def calc():
        pre=parameters(params)
        return [val(pre,k,l) for k,l in WIN]
    def coeff(V,j):return [int((v[0]-V[0][0])[j]) for v in V[1:]]
    s=chi0**2%p
    J=[]
    for k,l in WIN:
        Y=(k+s*l+e0)%p
        J.append([int(k3*w%p) for w in [6*l*chi0*Y*Y,3*Y*Y,k,l]])
    jac=nmod_mat([[(a-b)%p for a,b in zip(row,J[0])] for row in J[1:]],p)
    assert int(jac.det())==566
    print('Initial parameters',chi0,e0,U0,V0,'Jacobian',jac.det(),flush=True)
    corr=jac.inv()
    # After dividing the height differences by h^3,
    # the same Jacobian determines each unknown coefficient.
    for j in range(1,d):
        N=j+4
        V=calc()
        assert all(not any(coeff(V,i)) for i in range(j+3))
        y=corr*nmod_mat(4,1,[(-w)%p for w in coeff(V,j+3)],p)
        for k,r in enumerate(params):r[j]=int(y[k,0])
    N=d+3
    V=calc()
    assert all(v[0]==V[0][0] for v in V)
    N=d
    return params,V
def data(order,hig,Vj):
    H,vals,u=Vj
    L=[];B=[];U=[];T=[];D=[]
    ih=inv(cut(1+u*u))
    X=cut(u-i);Y=cut(u+i)
    for key in zip(order,hig):
        r,Q,v,s,E,r1,r2=vals[key]
        c=cut(Q+i*r);b=cut(Q-i*r)
        y,z=cut(X*c*ih),cut(Y*b*ih)
        L.append(cut(y*r));B.append(cut(z*r))
        U.append(y);T.append(z)
        D.extend([cut(r1),cut(r2)])
        X,Y=cut(y*c),cut(z*b)
    assert cut(sum(L))==one and cut(sum(B))==one
    return L,B,U,T,D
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
        # Only the residual columns are divided by the variable.
        assert not np.any((M[0][:,cols]-M[0][:,piv]@R[:,cols])%p)
        M[:-1,:,cols]=(M[1:,:,cols]-np.ascontiguousarray(M[1:,:,piv])@np.ascontiguousarray(R[:,cols]))%p
        M=M[:-1]
    return ranks
def setup():
    global m,n,chi0,e0,U0,V0,WIN,order
    m,n=1,7
    WIN=[(0,4),(0,5),(1,2),(1,3),(1,7)]
    order=tuple('12'.index(c) for c in "22212222")
    assert len(words(order))==113
    chi0=div(1,R)
    e0=(-3)%p
    U0=div(-7,4)
    V0=div(-7,8)
    for k in range(m+1):
        for l in range(n+1):
            Y=2*k+l
            val=(Y-4)*(Y-5)*(Y-9)
            assert val<=0 and ((val==0)==((k,l) in WIN))
def invcheck(d,params,V):
    rows=[]
    for j,hig in words(order):
        L,B,U,T,D=data(order,hig,V[j])
        rows.append([one]+[cut(y*x) for k,y in enumerate(L) for l,x in enumerate(B) if k!=l]+D)
    rr=rank(rows,d,len(rows[0])-2)
    assert len(rows[0])==73 and rr[-1]==71
    print('Invariants, words, columns and ranks',len(rows),len(rows[0]),rr,flush=True)
    return rr
