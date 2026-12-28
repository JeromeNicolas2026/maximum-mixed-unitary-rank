"""Generate witnesses for products.py. This program is unnecessary for verification."""
from pathlib import Path
import numpy as np
from flint import nmod_mat
from products import coefficients, check, PRIME as p, verifier

def pivots(A):
    Z,r = nmod_mat(A.tolist(),p).rref()
    if not r:
        return np.empty(0,dtype=int),np.zeros((0,A.shape[1]),dtype=np.int64)
    R = np.array([[int(Z[i,j]) for j in range(A.shape[1])] for i in range(r)],dtype=np.int64)
    return (R!=0).argmax(axis=1), R

def generate(rows,d,target):
    M=coefficients(rows,d)
    w=M.shape[2]
    C=np.zeros((d,w,w),dtype=np.int64)
    C[0]=np.eye(w,dtype=np.int64)
    assert w*p*p+p<2**63
    # Invariant: A C = delta^k M modulo delta^d for the full input matrix A.
    for k in range(d):
        piv,R=pivots(M[0])
        if len(piv)>=target:
            piv=piv[:target]
            idx,_=pivots(M[0][:,piv].T)
            assert len(idx)==target
            block=M[0][idx][:,piv]
            I=nmod_mat(block.tolist(),p).inv()
            Z=np.array([[int(I[i,j]) for j in range(target)] for i in range(target)],dtype=np.int64)
            result=(np.ascontiguousarray(C[:k+1,:,piv])@Z)%p
            assert check(rows,d,target,idx,result)==k
            return idx.astype(np.uint16),result.astype(np.uint16)
        rest=np.setdiff1d(np.arange(w),piv)
        if len(piv):
            L=np.ascontiguousarray(R[:,rest])
            M[:,:,rest]=(M[:,:,rest]-np.ascontiguousarray(M[:,:,piv])@L)%p
            C[:k+1,:,rest]=(C[:k+1,:,rest]-np.ascontiguousarray(C[:k+1,:,piv])@L)%p
            C[1:k+2,:,piv]=C[:k+1,:,piv].copy()
            C[0,:,piv]=0
        assert not M[0][:,rest].any()
        M[:-1,:,rest]=M[1:,:,rest].copy()
        M=M[:-1]
    raise ArithmeticError('Insufficient precision')

def build():
    data={}
    def write(rank,block,rows,d,target):
        key=str(rank)+'_'+block
        indices,C=generate(rows,d,target)
        data[key+'_rows']=indices
        data[key+'_C']=C
        print('built',key,target,len(C)-1,flush=True)
    for rank in range(25,30):
        verifier.controle(rank,witness=write)
    assert len(data)==90
    np.savez_compressed(Path(__file__).with_name('generated.npz'),**data)

if __name__ == '__main__':
    build()
