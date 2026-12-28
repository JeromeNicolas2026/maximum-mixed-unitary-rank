"""Direct check of the ordered products by modular Schur complements."""
if not __debug__: raise RuntimeError('Enable assertions.')
from random import Random
import jets as f
from verifier import ORDRES,PENT
from flint import nmod_mat
from jets import p,one,cut,inv
import numpy as np
def piv(A):
    B,r=nmod_mat(A.tolist(),p).rref()
    return np.array([next(j for j in range(A.shape[1]) if B[i,j]) for i in range(r)],dtype=int)

def schur(M):
    ranks=[]
    w0=M.shape[2]
    while True:
        d,h,w=M.shape
        J=piv(M[0])
        r=len(J)
        ranks.append(w0-w+r)
        print(ranks[-1],end=" " if w-r>2 else "",flush=True)
        if w-r<=2 or d==1 or h==r:break
        if not r:
            M=M[1:];continue
        I=piv(M[0,:,J])
        assert len(I)==r
        R=np.setdiff1d(np.arange(h),I)
        K=np.setdiff1d(np.arange(w),J)
        def block(i,j):
            return [nmod_mat(A[np.ix_(i,j)].tolist(),p) for A in M]
        D=block(I,J)
        B=block(R,J)
        T=block(I,K)
        L=block(R,K)
        del M
        invd=D[0].inv()
        for j in range(d):
            T[j]=invd*T[j]
            for k in range(j+1,d):T[k]=T[k]-D[k-j]*T[j]
            for k in range(j,d):L[k]=L[k]-B[k-j]*T[j]
        assert not L[0].rank()
        M=np.array([A.tolist() for A in L[1:]],dtype=np.int32)
        del D,B,T,L
    print()
    return ranks[-1]
def direct(r):
    O=ORDRES[r]
    pent=PENT[r]
    m,n,q=[O.count(k) for k in '12*']
    assert r==1+3*(m+n+1)+q+2*O.count(str(pent+1))
    w=r*r-r+1
    d=39 if q else 13
    print('Rank',r,'maximum degree',d-1,flush=True)
    params,V=f.main(q,d,m,n,pent)
    order=tuple('123*'.index(x) for x in O)
    words=f.words(order)
    rng=Random(1701)
    pairs=[(i,j) for i in range(r) for j in range(r) if i!=j]
    nb=w*13//10
    M=np.zeros((d,nb,w),dtype=np.int32)
    M[0,:,0]=1
    seen=set()
    h=0
    while h<nb:
        rng.shuffle(words)
        for j,bits in words:
            if h==nb:break
            shifts=tuple(rng.randrange(10) if a==pent else rng.randrange(3) if bit==0 and a<3 else 0 for bit,a in zip(bits,order))
            key=(j,bits,shifts)
            if key in seen:continue
            seen.add(key)
            _,_,U,T=f.data(order,bits,V[j])
            z=[one]
            for a,k in enumerate(order):
                if k==3:z.append(U[a]);continue
                v=V[j][1][k,bits[a]][4]
                if k==pent:
                    sh=shifts[a]
                    block=f.O[bits[a]][2 if sh<5 else 3]
                    z.extend(cut(U[a]*f.sub(block[(t+sh)%5],v)) for t in range(5))
                    continue
                triple=[one,v,inv(v)]
                z.extend(cut(U[a]*triple[(t+shifts[a])%3]) for t in range(3))
            assert len(z)==r
            y=[inv(v) for v in z]
            for l,(a,b) in enumerate(pairs,1):
                t=cut(z[a]*y[b])
                M[:len(t),h,l]=list(map(int,t.coeffs()))
            h+=1
    print('Matrix',nb,w,flush=True)
    t0=schur(M)
    assert t0==w-2
if __name__=='__main__':
    import sys
    for j in sys.argv[1:] or sorted(ORDRES):direct(int(j))
