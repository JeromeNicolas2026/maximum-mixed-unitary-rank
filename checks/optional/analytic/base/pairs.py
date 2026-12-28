"""Check every two-position sector on all eligible words through degree five."""
if not __debug__: raise RuntimeError('Enable assertions.')
from itertools import combinations
from collections import Counter
from jets import rank
from verifier import prepare, ORDRES

def controle(p):
    d=6
    ordre,positions,data,_,pent=prepare(p,d)
    def taille(a):return 5 if ordre[a]==pent else 3
    def perm(n):
        for s in range(n):
            for e in ([1,-1] if n==5 else [1]):
                yield [(s+e*j)%n for j in range(n)]
    stats=Counter()
    for a,b in combinations(positions,2):
        rows=[]
        n,m=taille(a),taille(b)
        for j in range(9):
            choix=[v for j0,h,L,R,v in data if j0==j and (n==5 or not h[a]) and (m==5 or not h[b])]
            for v in choix:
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
        # No numbered group between a and b: neighbours, possibly across *.
        slow = not any(k in positions for k in range(a+1,b))
        expected=([c] if c>8 else ([4,4,4,4,6,8] if slow else [4,8]))
        assert tr==expected,(p,a,b,tr,expected)
        print("p=%d  pair=(%d,%d)"%(p,a+1,b+1),tr)
    print('Pair counts by (rank, sufficient degree)',dict(sorted(stats.items())))
    assert sum(stats.values())==28
if __name__=="__main__":
    for p in sorted(ORDRES):controle(p)
