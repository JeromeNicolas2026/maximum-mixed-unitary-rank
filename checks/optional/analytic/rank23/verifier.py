"""Check all 112 words in the original phase coordinates."""
if not __debug__: raise RuntimeError('Enable Python assertions.')
import jets as f
from jets import *
from collections import Counter
ORDER=(0,0,0,1,0,0,0)
def control(d):
    params,V=f.main(d)
    a,B,E,T,C,z,v=params
    lam,rho,weights,loc,coef,eta=f.parameters(params)
    w=ORDER
    n=len(w)
    data=[]
    invrows=[]
    anrows=[]
    R1=next(w for w in range(1,p) if (w*w+218)%p==0)
    R2d=div(R1*R2*R3,4)
    assert (R2d*R2d+334)%p==0
    print('Square roots for the reference pair',R1,R2d)
    words=f.words(w)
    assert len(words)==len(set(words))==112
    for j,hig in words:
        L,R,U,M=f.data(w,hig,V[j])
        X,q,W=V[j][3:]
        S,Sb=cut(sum(L)),cut(sum(R))
        re=cut(half*(S+Sb));im=cut(-i*half*(S-Sb))
        assert not cut(W*W-1-4*u*q)
        assert not cut(W*re+t*(q+X**2-C))
        assert not cut((W+2*t*S)*(W+2*t*Sb)-1-4*u*C)
        if sum(WIN[j]) in (1,2):
            rad=R1 if sum(WIN[j])==1 else R2d
            y=cut(2*t*rad*sqrt(cut(-q*div(1,rad*rad))))
        else:
            assert not q
            y=zero
        pair=[cut(W+i*y),cut(W-i*y)]
        assert cut(pair[0]*pair[1])==one
        assert cut(half*sum(pair))==cut(W)
        # Multiplier for P=|dW+S|²−d²−C, divided by t².
        mu=cut((q+X**2-C)*inv(W*im))
        assert not cut(re+t*mu*im)
        F=cut(-i*S-T*W-half*mu*(W+2*t*S))
        Fb=cut(i*Sb-T*W-half*mu*(W+2*t*Sb))
        for b in range(2):assert not cut(pair[1-b]*F-pair[b]*Fb)
        H=cut(W*im-2*u*T*q+u*(B+2*T)*S*Sb)
        formes={}
        D=[]
        for pos,key in enumerate(zip(w,hig)):
            nu,g=key
            x=V[j][1][key][4]
            Z=[cut(U[pos]*b) for b in [one,x,inv(x)]]
            Zb=[cut(M[pos]*b) for b in [one,inv(x),x]]
            assert all(cut(y*x)==one for y,x in zip(Z,Zb))
            assert not cut(L[pos]-weights[nu]*sum(Z))
            assert not cut(R[pos]-weights[nu]*sum(Zb))
            G=cut(i*W+i*eta*(2*sum(L[:pos])+L[pos]-S)+2*u*(B+2*T)*S-t*mu*(W+2*t*S))
            Gb=cut(-i*W-i*eta*(2*sum(R[:pos])+R[pos]-Sb)+2*u*(B+2*T)*Sb-t*mu*(W+2*t*Sb))
            tau,AR,BR,_=loc[nu]
            e=zero
            for b in range(3):
                g=G+coef[nu]*((AR-i*BR)*Z[(b+1)%3]+(AR+i*BR)*Z[(b+2)%3])
                gb=Gb+coef[nu]*((AR+i*BR)*Zb[(b+1)%3]+(AR-i*BR)*Zb[(b+2)%3])
                assert not cut(Zb[b]*g-Z[b]*gb)
                e+=half*((AR-i*BR)*Zb[b]*Z[(b+1)%3]+(AR+i*BR)*Z[b]*Zb[(b+1)%3])
            assert cut(e)==V[j][1][key][1].truncate(d)
            H+=weights[nu]*coef[nu]*e-i*half*eta*(sum(R[:pos])*L[pos]-sum(L[:pos])*R[pos])
            formes[pos]=(Z,Zb)
            D.extend([L[pos]*R[pos],cut(e)])
        assert cut(H)==V[0][0].truncate(d)
        invrows.append([one,q]+[x*W for x in L+R]+[x*y for k,x in enumerate(L) for l,y in enumerate(R) if k!=l]+D)
        if not q.is_zero():anrows.append([W]+L+R)
        data.append((j,hig,L+[W],R+[W],formes,pair))
    print('Constraints, stationarity and height verified for',len(data),'words modulo t^'+str(d))
    return data,invrows,anrows
def sectors(d,data,invrows,anrows):
    n=len(ORDER)
    assert len(invrows)==112 and len(anrows)==27
    r1=rank(invrows,d,70);r2=rank(anrows,d,15)
    assert r1[-1]==70 and r2[-1]==15
    print("Invariants",r1,'antisymmetric sector of the reference pair',r2,flush=True)
    rpos=4+4*n
    trace=[]
    for a in range(n):
        rows=[];rowsd=[]
        for j,hig,L,R,formes,pair in data:
            if hig[a]:continue
            z,wc=formes[a]
            def evaluation(s):
                Z=z[s:]+z[:s]
                W=wc[s:]+wc[:s]
                row=[W[b]*Z[c] for b in [1,2] for c in range(3) if b!=c]
                row.extend(v*y for vec,ext in [(W,L),(Z,R)] for v in vec[:2]
                           for k,y in enumerate(ext) if k!=a)
                return row,W[:2]+Z[:2]
            ref,ref2=evaluation(0)
            for s in (1,2):
                k,l=evaluation(s)
                rows.append([x-y for x,y in zip(k,ref)])
                if pair[0]!=pair[1]:rowsd.append([x-y for x,y in zip(l,ref2)])
        assert len(rows[0])==rpos
        tr=rank(rows,d,rpos)
        tr2=rank(rowsd,d,4)
        assert tr[-1]==32 and tr2[-1]==4
        print('position',a,tr,tr2,flush=True)
        trace.append(len(tr)-1)
    print("position rank",rpos,'degrees',trace,flush=True)
    stats=Counter()
    for a,b in combinations(range(n),2):
        rows=[]
        for j in range(len(WIN)):
            choix=[v for j0,hig,L,R,v,pair in data if j0==j and not hig[a] and not hig[b]]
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
        if tr[-1]!=8: print("FAIL pair",a,b,tr)
        assert tr[-1]==8
        stats[len(tr)-1]+=1
    print('pairs of rank 8 by sufficient degree',dict(sorted(stats.items())))
    print("total",70+15+(rpos+4)*n+8*sum(stats.values()),flush=True)
    assert 70+15+(rpos+4)*n+8*sum(stats.values())==505
if __name__=='__main__':
    d=18
    sectors(d,*control(d))
