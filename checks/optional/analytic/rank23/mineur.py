"""Square minor on 505 contacts. Degree 8 suffices for each entry."""
import json
from pathlib import Path
import jets as f
from flint import nmod_mat as Mat
if not __debug__: raise RuntimeError('Enable assertions.')
p=f.p
order=(0,0,0,1,0,0,0)
def construire():
    d=9
    _,V=f.main(d)
    m=json.loads(Path(__file__).with_suffix('.json').read_text())
    rows,cols=m['lignes'],m['colonnes']
    assert len(rows)==len(cols)==len(set(cols))==505
    assert min(cols)>=0 and max(cols)<=506
    assert len(set((a,tuple(b)) for a,b in rows))==505
    words=f.words(order)
    couples=[None]+[(i,j) for i in range(23) for j in range(23) if i!=j]
    cols=[couples[j] for j in cols]
    print('Omitted columns',[a for a in couples if a not in cols])
    jets=[[] for _ in range(d)]
    for pos,shift in rows:
        assert 0<=pos<len(words) and len(shift)==8
        j,b=words[pos]
        _,_,U,_=f.data(order,b,V[j])
        beta=[]
        for a,key in enumerate(zip(order,b)):
            assert shift[a] in range(1 if b[a] else 3)
            v=V[j][1][key][4]
            tr=[f.one,v,f.inv(v)]
            beta.extend(f.cut(U[a]*tr[(l+shift[a])%3]) for l in range(3))
        q,W=V[j][4:]
        assert shift[7] in range(1 if not q else 2)
        y=f.zero
        if sum(b)<=2:
            g=53 if sum(b)==1 else 217
            y=f.cut(2*f.t*g*f.sqrt(f.cut(-q*pow(g*g,-1,p))))
        else: assert not q
        if shift[7]:y=-y
        assert f.cut(W*W+y*y)==f.one
        beta.extend([W+f.i*y,W-f.i*y])
        bar=list(map(f.inv,beta))
        row=[f.one if c is None else f.cut(bar[c[0]]*beta[c[1]]) for c in cols]
        for k in range(d):jets[k].append([int(v[k]) for v in row])
    return jets
def leading(M):
    coeff=1;valuation=0;n=505
    for degree,r in enumerate([211,178,93,14,7,0,1,0,1]):
        assert len(M)==9-degree and len(M[0])==n
        if r:
            def block(i,j,k,l):return [Mat([row[k:l] for row in a[i:j]],p) for a in M]
            A=block(0,r,0,r)
            h=int(A[0].det());assert h
            coeff=coeff*h%p
            print('Degree',degree,'size',r,'constant determinant',h)
            if r==n:return valuation,coeff
            B=block(0,r,r,n);C=block(r,n,0,r);D=block(r,n,r,n)
            inv=A[0].inv()
            for u in range(len(M)):
                v=inv*B[u]
                for k in range(u,len(M)):
                    D[k]=D[k]-C[k-u]*v
                    if k>u:B[k]=B[k]-A[k-u]*v
            assert not D[0].rank()
            M=[a.tolist() for a in D[1:]]
        else:
            assert all(not x for row in M[0] for x in row)
            M=M[1:]
        n-=r;valuation+=n
    raise AssertionError
if __name__=="__main__":
    res=leading(construire())
    print('Valuation and coefficient',res)
    assert res==(448,191)
