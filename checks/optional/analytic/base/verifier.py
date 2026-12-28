"""Check the original equations and three families of matrices for the five initial chains."""
if not __debug__: raise RuntimeError('Enable assertions.')
from itertools import combinations
from collections import Counter
import jets as f
from jets import cut,inv,one,zero,i,t,u,half,rank

ORDRES={25:"12131121",26:"12131*121",27:"12131121",28:"12131*121",29:"12131121"}
PENT={25:-1,26:-1,27:2,28:2,29:1}

class AngularFailure(ArithmeticError):
    """A phase equation failed for the specified rank, word and position."""

def prepare(p,d,*,area_sign=1):
    """Check all words before selecting any matrix rows.

    The negative control alone takes area_sign=-1. This changes only
    the area term in the angular gradient, not the input or height.
    """
    assert area_sign in (1,-1)
    mot=ORDRES[p]
    pent=PENT[p]
    ordre=tuple('123*'.index(x) for x in mot)
    N=len(ordre)
    m,n,q=[ordre.count(nu) for nu in (0,1,3)]
    M=m+n+1
    assert p==1+3*M+q+2*(ordre.count(pent))
    print('\nRank',p,'order',mot,"modulo δ^"+str(d),flush=True)
    params,V=f.main(q,d,m,n,pent)
    rho,loc,poids,B,eta,C,A=f.parameters(params,q,m)
    tau,H,G,base=loc
    assert all(int(x[0]) for x in (tau,3-tau,1+tau,rho,G))
    assert cut((2*tau*G)**2-(3-tau)*(1+tau))==zero
    positions=[a for a in range(N) if ordre[a]!=3]
    mots=f.words(ordre)
    assert len(mots)==len(set(mots))==116
    assert Counter(j for j,h in mots)==dict(enumerate((20,20,20,20,10,10,10,5,1)))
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
            F=i+i*area_sign*eta*(2*sum(L[:a])+L[a]-S)+2*u*A*S-lam*(1+2*t*S)
            Fb=-i-i*area_sign*eta*(2*sum(R[:a])+R[a]-Sb)+2*u*A*Sb-lam*(1+2*t*Sb)
            Y+=eta*(sum(R[:a])*L[a]-sum(L[:a])*R[a])*(-i*half)
            assert not cut(U[a]*T[a]-1)
            if b==3:
                if cut(R[a]*F-L[a]*Fb): raise AngularFailure(p,j,h,a)
                assert not cut(L[a]-rho*U[a])
                continue
            x=V[j][1][b,h[a]][4]
            if b==pent:
                z=[cut(U[a]*f.sub(k,x)) for k in f.O[h[a]][2]]
                w=[cut(T[a]*f.sub(k,x)) for k in f.O[h[a]][3]]
                assert not cut(sum(z)*poids[b]-L[a])
                assert not cut(sum(w)*poids[b]-R[a])
                e=zero
                def voisin(y,c):
                    return y[c-1]+y[(c+1)%5]-y[c-2]-y[(c+2)%5]
                for c in range(5):
                    assert not cut(w[c]*z[c]-1)
                    g=F+B[b]*voisin(z,c)
                    gb=Fb+B[b]*voisin(w,c)
                    if cut(w[c]*g-z[c]*gb): raise AngularFailure(p,j,h,a,c)
                    e+=half*w[c]*voisin(z,c)
                assert not cut(e-V[j][1][b,h[a]][1])
                Y+=B[b]*poids[b]*e
                formes[a]=(z,w)
                internes.extend([cut(e),cut(L[a]*R[a])])
                continue
            z=[cut(U[a]*k) for k in [one,x,inv(x)]]
            w=[cut(T[a]*k) for k in [one,inv(x),x]]
            assert not cut(sum(z)*poids[b]-L[a])
            assert not cut(sum(w)*poids[b]-R[a])
            e=zero
            for c in range(3):
                assert not cut(w[c]*z[c]-1)
                g=F+B[b]*((H-i*G)*z[(c+1)%3]+(H+i*G)*z[(c+2)%3])
                gb=Fb+B[b]*((H+i*G)*w[(c+1)%3]+(H-i*G)*w[(c+2)%3])
                if cut(w[c]*g-z[c]*gb): raise AngularFailure(p,j,h,a,c)
                e+=half*((H-i*G)*w[c]*z[(c+1)%3]+(H+i*G)*z[c]*w[(c+1)%3])
            assert not cut(e-V[j][1][b,h[a]][1])
            Y+=B[b]*poids[b]*e
            formes[a]=(z,w)
            internes.extend([cut(e),cut(L[a]*R[a])])
        assert not cut(Y-V[0][0])
        data.append((j,h,L+[one],R+[one],formes))
        invariants.append([one]+L+R+[cut(a*b) for k,a in enumerate(L) for l,b in enumerate(R) if k!=l]+internes)
    print('Words checked for constraint, stationarity and height',len(mots))
    return ordre,positions,data,invariants,pent

def controle(p, witness=None):
    """Use elimination by default. A witness callback checks the nine
    matrix blocks directly, leaving projections and pairs to the proofs."""
    d=40 if '*' in ORDRES[p] else 16
    ordre,positions,data,invariants,pent=prepare(p,d)
    N,M=len(ordre),len(positions)
    # All rows in the invariant sector.
    w=1+N*(N+1)+2*M
    assert len(invariants[0])==w
    if witness is not None:
        witness(p, 'inv', invariants, d, w-2)
    else:
        rr=rank(invariants,d,w-2)
        assert rr[-1]==w-2
        print("Invariants",w,'columns',rr)
        for j,k in combinations((0,1,3),2):
            proj=[]
            for ell in (j,k):
                Z=[L[:N] for h0,h,L,R,formes in data if h0==ell]
                proj.extend([[x-y for x,y in zip(row,Z[0])] for row in Z[1:]])
            rr=rank(proj,d,N-1)
            assert rr[-1]==N-1
            print("Projections",j,k,rr)
    total=w-2
    def taille(a):return 5 if ordre[a]==pent else 3
    def perm(n):
        for s in range(n):
            for e in ([1,-1] if n==5 else [1]):
                yield [(s+e*j)%n for j in range(n)]
    for a in positions:
        rows=[]
        n=taille(a)
        rpos=n*(n-1)-2+2*(n-1)*N
        for j,h,L,R,formes in data:
            if h[a] and n==3:continue
            z,wc=formes[a]
            def evaluation(P):
                Z=[z[k] for k in P]
                W=[wc[k] for k in P]
                row=[W[b]*Z[c] for b in range(n) for c in range(n)
                    if c!=b and (b,c) not in [(0,1),(0,2)]]
                row.extend(v*y for vec,ext in [(W,L),(Z,R)] for v in vec[:-1]
                           for k,y in enumerate(ext) if k!=a)
                return row
            it=perm(n)
            ref=evaluation(next(it))
            for P in it:rows.append([x-y for x,y in zip(evaluation(P),ref)])
        assert len(rows[0])==rpos
        if witness is not None:
            witness(p, 'pos'+str(a+1), rows, d, rpos)
            continue
        tr=rank(rows,d,rpos)
        print("Position",a,'target',rpos,'ranks',tr,flush=True)
        assert tr[-1]==rpos
        total+=rpos
    if witness is not None:
        return
    stats=Counter()
    for a,b in combinations(positions,2):
        rows=[]
        n,m=taille(a),taille(b)
        for j in range(9):
            choix=[v for j0,h,L,R,v in data if j0==j and (n==5 or not h[a]) and (m==5 or not h[b])]
            for v in choix[:4]:
                z,y=v[a]
                v0,wc=v[b]
                for P in list(perm(n))[1:]:
                    for Q in list(perm(m))[1:]:
                        rows.append([(y[P[k]]-y[k])*(v0[Q[l]]-v0[l])
                                     for k in range(n-1) for l in range(m-1)]
                                   +[(z[P[k]]-z[k])*(wc[Q[l]]-wc[l])
                                     for k in range(n-1) for l in range(m-1)])
        c=2*(m-1)*(n-1)
        assert len(rows[0])==c
        tr=rank(rows,d,c)
        assert tr[-1]==c,(a,b,tr)
        stats[c,len(tr)-1]+=1
        total+=c
    print('Pair counts by (rank, sufficient degree)',dict(sorted(stats.items())))
    assert total==p*p-p-1
    print('Total rank',total,flush=True)
if __name__=="__main__":
    for p in sorted(ORDRES):controle(p)
