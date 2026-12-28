"""Check the original equations and three families of matrices for the rank-22 chain."""
if not __debug__: raise RuntimeError('Enable assertions.')
from itertools import combinations
from collections import Counter
import jets as f
from jets import cut,inv,one,zero,i,t,u,half,rank

ORDRES=["1112111"]
def controle(mot):
    ordre=tuple('123*'.index(x) for x in mot)
    N=len(ordre)
    m,n,q=[ordre.count(nu) for nu in (0,1,3)]
    M=m+n
    p=1+3*M+q
    d=18
    print('\nRank',p,'order',mot,"modulo δ^"+str(d),flush=True)
    params,V=f.main(q,d,m,n)
    rho,loc,poids,B,eta,C,A=f.parameters(params,q,m)
    for tau,H,G,base in loc:
        assert all(int(x[0]) for x in (tau,3-tau,1+tau,rho,G))
        assert cut((2*tau*G)**2-(3-tau)*(1+tau))==zero
    positions=[a for a in range(N) if ordre[a]!=3]
    mots=f.words(ordre)
    assert len(mots)==len(set(mots))==101
    data=[]
    invariants=[]
    for j,h in mots:
        L,R,U,T=f.data(ordre,h,V[j])
        S=sum(L)
        Sb=sum(R)
        re=cut((S+Sb)*half)
        im=cut((S-Sb)*(-i*half))
        # Evaluate the constraint, its multiplier before normalization
        # and the energy in the original coordinates.
        assert not cut(re+t*(S*Sb-C))
        lam=cut(-re*inv(im))
        Y=im+u*A*S*Sb
        formes={}
        internes=[]
        for a,b in enumerate(ordre):
            F=i+i*eta*(2*sum(L[:a])+L[a]-S)+2*u*A*S-lam*(1+2*t*S)
            Fb=-i-i*eta*(2*sum(R[:a])+R[a]-Sb)+2*u*A*Sb-lam*(1+2*t*Sb)
            Y+=eta*(sum(R[:a])*L[a]-sum(L[:a])*R[a])*(-i*half)
            assert not cut(U[a]*T[a]-1)
            if b==3:
                assert not cut(R[a]*F-L[a]*Fb)
                assert not cut(L[a]-rho*U[a])
                continue
            tau,H,G,base=loc[b]
            x=V[j][1][b,h[a]][4]
            z=[cut(U[a]*k) for k in [one,x,inv(x)]]
            w=[cut(T[a]*k) for k in [one,inv(x),x]]
            assert not cut(sum(z)*poids[b]-L[a])
            assert not cut(sum(w)*poids[b]-R[a])
            e=zero
            for c in range(3):
                assert not cut(w[c]*z[c]-1)
                g=F+B[b]*((H-i*G)*z[(c+1)%3]+(H+i*G)*z[(c+2)%3])
                gb=Fb+B[b]*((H+i*G)*w[(c+1)%3]+(H-i*G)*w[(c+2)%3])
                assert not cut(w[c]*g-z[c]*gb)
                e+=half*((H-i*G)*w[c]*z[(c+1)%3]+(H+i*G)*z[c]*w[(c+1)%3])
            assert not cut(e-V[j][1][b,h[a]][1])
            Y+=B[b]*poids[b]*e
            formes[a]=(z,w)
            internes.extend([cut(e),cut(L[a]*R[a])])
        assert not cut(Y-V[0][0])
        data.append((j,h,L+[one],R+[one],formes))
        invariants.append([one]+L+R+[cut(a*b) for k,a in enumerate(L) for l,b in enumerate(R) if k!=l]+internes)
    print('Words checked for constraint, stationarity and height',len(mots))
    # All rows in the invariant sector.
    w=1+N*(N+1)+2*M
    assert len(invariants[0])==w
    rr=rank(invariants,d,w-2)
    assert rr[-1]==w-2
    print("Invariants",w,'columns',rr)
    print('Sufficient degree for invariants',len(rr)-1)
    # Each triangle has two orbits of ordered pairs.
    # Omit (0,1) or (0,2) in the respective orbits. Omit index 2 for couplings.
    rpos=4+4*N
    trace=[]
    for a in positions:
        rows=[]
        for j,h,L,R,formes in data:
            if h[a]:continue
            z,wc=formes[a]
            def evaluation(s):
                Z=z[s:]+z[:s]
                W=wc[s:]+wc[:s]
                row=[W[b]*Z[c] for b in [1,2] for c in range(3) if b!=c]
                row.extend(v*y for vec,ext in [(W,L),(Z,R)] for v in vec[:2]
                           for k,y in enumerate(ext) if k!=a)
                return row
            ref=evaluation(0)
            for s in (1,2):rows.append([x-y for x,y in zip(evaluation(s),ref)])
        assert len(rows[0])==rpos
        tr=rank(rows,d,rpos)
        assert tr[-1]==rpos
        trace.append(len(tr)-1)
    print('Rank at every position',rpos,'sufficient degrees',trace,flush=True)
    # Eight columns per pair. Only D,D configurations contribute.
    # At most four configurations per profile, in combination order.
    stats=Counter()
    for a,b in combinations(positions,2):
        rows=[]
        for j in range(7):
            choix=[v for j0,h,L,R,v in data if j0==j and not h[a] and not h[b]]
            for v in choix[:4]:
                z,y=v[a]
                v0,wc=v[b]
                for sa in (1,2):
                    for sb in (1,2):
                        rows.append([(y[(k+sa)%3]-y[k])*(v0[(l+sb)%3]-v0[l])
                                     for k in range(2) for l in range(2)]
                                   +[(z[(k+sa)%3]-z[k])*(wc[(l+sb)%3]-wc[l])
                                     for k in range(2) for l in range(2)])
        assert len(rows[0])==8
        tr=rank(rows,d,8)
        assert tr[-1]==8,(a,b,tr)
        stats[len(tr)-1]+=1
    print('Rank 8 for every pair, counts by sufficient degree',dict(sorted(stats.items())))
    assert w+rpos*M+8*sum(stats.values())==p*p-p+1
    print('Total rank',w-2+rpos*M+8*sum(stats.values()),flush=True)
if __name__=="__main__":
    for mot in ORDRES:controle(mot)
