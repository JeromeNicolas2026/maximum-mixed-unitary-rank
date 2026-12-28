"""Check the Smith exponents and the off-diagonal coupling at the singleton."""
import argparse
import sys
from pathlib import Path
import numpy as np
from flint import nmod_mat
sys.path.insert(0,str(Path(__file__).resolve().parent/'base'))
import verifier, jets
P=1297
def serie(rows,d):
    M=np.zeros((d,len(rows),len(rows[0])),dtype=np.int64)
    for i,r in enumerate(rows):
        for j,x in enumerate(r):
            a=x.truncate(d).coeffs()
            M[:len(a),i,j]=list(map(int,a))
    return M

def mul(A,B):
    h=min(len(A),len(B))
    assert h*A.shape[2]*P**2<2**63
    return np.array([sum(A[j]@B[k-j] for j in range(k+1))%P for k in range(h)])
def decompose(M):
    """Construct an invertible V with independent normalized columns of M V.
    At step k all still active columns are divisible by delta^k.
    Older pivots of order u<k are used with multiplier delta^(k-u),
    so their normalized leading vectors can participate at every step.
    The final multiplication verifies the certificate from scratch.
    """
    d,h,w=M.shape
    V=np.zeros((d,w,w),dtype=np.int64)
    V[0]=np.eye(w,dtype=np.int64)
    e=np.full(w,-1)
    for k in range(d):
        Z=mul(M[:k+1],V[:k+1])
        W=np.stack([Z[u,:,j] if u>=0 else Z[k,:,j] for j,u in enumerate(e)],axis=1)
        cols=np.argsort(np.where(e<0,k,e),kind='stable')
        red,r=nmod_mat(W[:,cols].tolist(),P).rref()
        if not r: continue
        R=np.array(red.tolist()[:r],np.int64)
        I=(R!=0).argmax(axis=1)
        J=np.delete(np.arange(w),I)
        assert np.all(e[cols[J]]<0)
        e[cols[I]]=np.where(e[cols[I]]<0,k,e[cols[I]])
        if r==w:
            Z=mul(M[:k+1],V[:k+1])
            assert nmod_mat(V[0].tolist(),P).rank()==w
            assert not any(np.any(Z[:u,:,j]) for j,u in enumerate(e))
            assert nmod_mat(np.stack([Z[u,:,j] for j,u in enumerate(e)],axis=1).tolist(),P).rank()==w
            return V,e
        for ri,j in enumerate(cols[I]):
            shift=k-e[j]
            V[shift:,:,cols[J]]=(V[shift:,:,cols[J]]-V[:d-shift,:,j,None]*R[ri,J])%P
    raise AssertionError('insufficient precision')

def run(p,short):
    d=22 if short else 39
    order,pos,data,inv,pent=verifier.prepare(p,d)
    assert jets.p==P
    A=serie(inv,d)
    names=(['1']+['L%d'%i for i in range(1,10)]+['R%d'%i for i in range(1,10)]
           +['L%dR%d'%(i,j) for i in range(1,10) for j in range(1,10) if i!=j]
           +['%s%d'%(s,k+1) for k in pos for s in ['E','Q']])
    I=[names.index(a) for a in ('E5','Q5','L4R5','L5R4','L5R6','L6R5','L4R6','L6R4')]
    omit=[names.index(a) for a in ('1','L9','R9','E9','Q9','E8','Q8','E4','Q4','L8R9','L9R8')]
    K=[i for i in range(A.shape[-1]) if i not in omit+I]
    rr={};a=[];b=[];c=[]
    for j in range(9):
        for bit in (0,1):
            ids=[s for s,(u,h,*_) in enumerate(data) if j==u and h[4]==bit]
            if ids:
                rr[j,bit]=ids[0]
                a.extend((s,ids[0]) for s in ids[1:])
        if j<8:b.append((rr[j,1],rr[j,0]))
        c.append(rr[j,1])
    def rows(idx):return np.stack([(A[:,j]-A[:,k])%P for j,k in idx],axis=1)
    assert len(a)==99 and len(b)==8 and len(K)==88
    assert not rows(a)[:,:,I].any()
    B=rows(a)[:,:,K].copy()
    C=rows(b)[:,:,K].copy()
    L=rows(b)[:,:,I].copy()
    V,beta=decompose(B)
    print("B",sorted(beta.tolist()))
    assert np.array_equal(np.bincount(beta),[24,20,11,5,1,8,6,2,1,4,2,0,1,0,1,1,0,0,0,0,0,1])
    if short: return
    W,alpha=decompose(L.transpose(0,2,1).copy())
    R=mul(W.transpose(0,2,1).copy(),mul(C,V))
    v=np.where(R!=0,np.arange(d)[:,None,None],1000).min(axis=0)
    pole=alpha[:,None]+beta[None,:]-v
    assert sorted(alpha.tolist())==[0,0,4,5,8,13,23,28]
    print('L',sorted(alpha.tolist()))
    print('largest poles (alpha,beta,v,coeff,pole)')
    terms=[]
    for i,j in zip(*np.where(pole>32)):
        terms.append((int(alpha[i]),int(beta[j]),int(v[i,j]),int(R[v[i,j],i,j])))
        print(int(alpha[i]),int(beta[j]),int(v[i,j]),int(R[v[i,j],i,j]),int(pole[i,j]))
    assert sorted(terms)==[(28,15,9,46 if p==26 else 601),(28,21,11,351 if p==26 else 999)]
    print('max',pole.max())
    assert pole.max()==38
    # Delete one column of each of the two physical relations, using the
    # terms in the reference with coefficients of Re S, Im S at degree zero.
    A0=np.delete(A,[names.index('L9'),names.index('R9')],axis=2)
    _,omega=decompose(A0)
    print('whole sector: maximum',max(omega),'sum',sum(omega))
    assert max(omega)==38 and sum(omega)==371
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--short',action='store_true',help='Check only B through degree 21')
    args=parser.parse_args()
    for p in (26,28):run(p,args.short)
