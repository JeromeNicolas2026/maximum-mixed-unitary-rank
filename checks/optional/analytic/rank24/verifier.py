"""Check all 113 words in the original coordinates."""
if not __debug__: raise RuntimeError('Enable Python assertions.')
import sem8 as f
from sem8 import i,p,P,one,zero,h as t,half,rank,cut,inv,combinations,div
from collections import Counter

def controle(d,params,V):
    a,b,K,loc=f.parameters(params)
    w=f.order
    n=len(w)
    data=[]
    def even(g):
        return g.truncate(d).compose(t*t)
    a3=even(a)*div(1,3)
    words=f.words(w)
    assert len(words)==len(set(words))==113
    for j,hig in words:
        f.N=d
        L,R,U,T,D=f.data(w,hig,V[j])
        f.N=2*d
        L,R,U,T=([even(g) for g in row] for row in (L,R,U,T))
        assert cut(sum(L))==one and cut(sum(R))==one
        u=even(V[j][2])
        Y=zero
        formes={}
        for pos,key in enumerate(zip(w,hig)):
            r,Q,z,s,E,r1,r2=V[j][1][key]
            v=cut(1-half*t*t*even(z)**2+i*t*even(z*s))
            vc=cut(1-half*t*t*even(z)**2-i*t*even(z*s))
            Z=[cut(U[pos]*b) for b in [one,v,vc]]
            B=[cut(T[pos]*b) for b in [one,vc,v]]
            assert all(cut(y*x)==one for y,x in zip(Z,B))
            assert cut(sum(Z)*a3-L[pos])==zero
            assert cut(sum(B)*a3-R[pos])==zero
            # Recompute R and its conjugate before reduction.
            c1=cut(sum(B[j]*Z[(j+1)%3] for j in range(3)))
            c2=cut(sum(Z[j]*B[(j+1)%3] for j in range(3)))
            assert cut(half*(c1+c2)-even(r1))==zero
            assert cut(-i*half*(c1-c2)-t**3*even(r2))==zero
            A0=even(loc[key[0]][1])
            B0=t*even(loc[key[0]][2])
            local=cut(half*((A0-i*B0)*c1+(A0+i*B0)*c2))
            assert local==even(E)
            Y+=local-i*half*(sum(R[:pos])*L[pos]-sum(L[:pos])*R[pos])
            # Angular gradient of the original energy plus u Re S.
            F=cut(a3*(u+i*(2*sum(L[:pos])+L[pos]-1)))
            Fc=cut(a3*(u-i*(2*sum(R[:pos])+R[pos]-1)))
            for k in range(3):
                g=F+(A0-i*B0)*Z[(k+1)%3]+(A0+i*B0)*Z[(k+2)%3]
                gc=Fc+(A0+i*B0)*B[(k+1)%3]+(A0-i*B0)*B[(k+2)%3]
                assert cut(B[k]*g-Z[k]*gc)==zero
            formes[pos]=(Z,B)
        assert cut(Y)==even(V[0][0])
        data.append((j,hig,L,R,formes))
    print('Words satisfying the constraints, stationarity and height equations modulo t^'+str(2*d),len(data))
    rpos=4+4*(n-1)
    trace=[]
    for a in range(n):
        rows=[]
        for j,hig,L,R,formes in data:
            if hig[a]:continue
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
        tr=rank(rows,2*d,rpos)
        if tr[-1]<rpos:print("FAIL position",a,tr)
        assert tr[-1]==rpos
        trace.append(len(tr)-1)
    print("position rank",rpos,'degrees',trace,flush=True)
    stats=Counter()
    for a,b in combinations(range(n),2):
        rows=[]
        for j in range(len(V)):
            choix=[v for j0,hig,L,R,v in data if j0==j and not hig[a] and not hig[b]]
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
        tr=rank(rows,2*d,8)
        if tr[-1]!=8: print("FAIL pair",a,b,tr)
        assert tr[-1]==8
        stats[len(tr)-1]+=1
    print('pairs of rank 8 by sufficient degree',dict(sorted(stats.items())))
    print("total",1+n*(n+1)-2+rpos*n+8*sum(stats.values()),flush=True)
    assert len(trace)==8 and sum(stats.values())==28
    assert 1+n*(n+1)-2+rpos*n+8*sum(stats.values())==551
    return data

if __name__=='__main__':
    f.setup()
    d=14
    params,V=f.solve(d)
    f.invcheck(d,params,V)
    controle(d,params,V)
