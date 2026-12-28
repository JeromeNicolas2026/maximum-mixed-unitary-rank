"""Additional check of the full matrix with 507 columns.

This test avoids shift differences and column decompositions.
Coefficients use the variable t.
"""
if not __debug__: raise RuntimeError('Enable Python assertions.')
import jets as f
from jets import nmod_mat,p,np
from verifier import control
from random import Random

def direct(data,d):
    rng=Random(708)
    indices=[]
    for j,(_,H,_,_,_,pair) in enumerate(data):
        shifts={tuple(0 for _ in H)+(0,)}
        for _ in range(7):
            shifts.add(tuple(0 if k else rng.randrange(3) for k in H)+(rng.randrange(2) if pair[0]!=pair[1] else 0,))
        for shift in sorted(shifts):indices.append((j,shift))
    print('Contacts in direct test',len(indices),'columns',507,flush=True)
    Z=np.zeros((d,len(indices),23),np.int64)
    B=np.zeros_like(Z)
    for k,(j,shift) in enumerate(indices):
        formes,pair=data[j][-2:]
        for b in range(2):
            for target,g in [(Z,pair[(b+shift[-1])%2]),(B,pair[(b+1+shift[-1])%2])]:
                g=g.truncate(d)
                target[:len(g),k,21+b]=list(map(int,g.coeffs()))
        for a,s in enumerate(shift[:7]):
            for target,z in zip((Z,B),formes[a]):
                for b in range(3):
                    g=z[(b+s)%3].truncate(d)
                    target[:len(g),k,3*a+b]=list(map(int,g.coeffs()))
    ix,jx=np.where(~np.eye(23,dtype=bool))
    M=np.zeros((d,len(indices),507),np.int64)
    M[0,:,0]=1
    for j in range(d):
        for k in range(j+1):M[j,:,1:]+=B[k][:,ix]*Z[j-k][:,jx]
        M[j]%=p
    # Direct matrix reduction over F_p.
    ranks=[]
    for j in range(d):
        zz,r=nmod_mat(M[0].tolist(),p).rref()
        ranks.append(r)
        if r>=505 or j==d-1:break
        T=np.asarray(zz.tolist(),np.int64)[:r]
        pivot=(T!=0).argmax(axis=1)
        cols=np.setdiff1d(np.arange(507),pivot)
        assert not np.any((M[0][:,cols]-M[0][:,pivot]@T[:,cols])%p)
        # The pivot columns already have independent constant terms.
        # Subtract the pivot combination and divide the residual column by t.
        # Products over the finite field use integer arithmetic throughout.
        Y=nmod_mat(T[:,cols].tolist(),p)
        for k in range(1,len(M)):
            X=nmod_mat(M[k][:,pivot].tolist(),p)
            M[k-1][:,cols]=(M[k][:,cols]-np.asarray((X*Y).tolist(),np.int64))%p
        M=M[:-1]
    print('Ranks from direct test',ranks,flush=True)
    assert ranks[-1]==505

if __name__=='__main__':
    direct(control(18)[0],13)
