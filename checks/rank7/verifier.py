"""Sept phases. Coefficients formels exacts modulo p, signes sur les réels avec Arb."""
import flint as f
from itertools import product,combinations
if not __debug__: raise RuntimeError('Assertions désactivées.')
p=1000000033
images=[402069790,28991413,282953565]
assert f.fmpz(p).is_prime()
f.ctx.prec=400
I=[49,22,19,32,29,43,38,10,21,11,20,12,28,13,7,47,34,6,5,45,36,4,41,30,23,17,35,46,25,44,18]
J=[21,27,42,4,32,38,39,15,36,33,28,25,23,20,40,37,8,13,10,16,5,31,34,1,30,41,9,6,11,18,22,45,7,47,17,3,14,48,35,52,46,43,51]
K=[6,9,13,15,27,31,34,42]
A=[i for i in range(50) if i not in K]
R=[1,2,8,16,0,14,3,39,48,24,40,17,33,29,12,21,10,25,35,49,45,36,43,11,20,44,47,37,5,7,22,46,32,4,18,23,41,30,38]
T4=[0,12,19,29]
FJ=[i for i in range(43) if i not in T4]
pairs=list(combinations(range(7),2))
def field(real):
    global re,scalar,matrix,z,o,h,u,a,w,c,N
    re=real
    scalar=f.arb if real else lambda x:f.nmod(x,p)
    matrix=f.arb_mat if real else lambda x:f.nmod_mat(x,p)
    z,o=scalar(0),scalar(1)
    h=c=o/2
    if real:
        u=(3*h).sqrt()-1
        a=scalar(3).sqrt()
        w=(1-u*u).sqrt()
    else:
        u,a,w=map(scalar,images)
        assert (u+1)**2==3*h and a**2==3 and w**2==1-u*u
def check(t):
    if re:assert t.contains(0) and abs(t)<f.arb('1e-80')
    else:assert t==z
def add(items):return sum(items,z)
class S:
    # Série tronquée jusqu'à l'indice N inclus
    def __init__(self,x=0):
        self.b=x if isinstance(x,list) else [x if not isinstance(x,int) else scalar(x)]+[z]*N
        assert len(self.b)==N+1
    def __getitem__(self,k):return self.b[k]
    def __add__(s,x):
        if not isinstance(x,S):return S([s[0]+x]+s.b[1:])
        return S([v+w for v,w in zip(s.b,x.b)])
    __radd__=__add__
    def __neg__(s):return S([-v for v in s.b])
    def __sub__(s,x):return s+(-x)
    def __rsub__(s,x):return -s+x
    def __mul__(s,x):
        if not isinstance(x,S):return S([v*x for v in s.b])
        return S([add(s[j]*x[i-j] for j in range(i+1)) for i in range(N+1)])
    __rmul__=__mul__
    def __truediv__(s,x):
        if not isinstance(x,S):return s*(o/x)
        inv=o/x[0]
        b=[]
        for i in range(N+1):
            b.append((s[i]-add(x[j]*b[i-j] for j in range(1,i+1)))*inv)
        return S(b)
    def root(s,v):
        check(s[0]-v*v)
        b=[v];inv=o/(2*v)
        for i in range(1,N+1):b.append((s[i]-add(b[j]*b[i-j] for j in range(1,i)))*inv)
        return S(b)
    def drop(s,d):
        for j in range(d):check(s[j])
        return S(s.b[d:]+[z]*d)
def tpow(j):return S([o if i==j else z for i in range(N+1)])
def profiles(U):
    t=tpow(1);m,l=U[:2]
    B=1+4*t+t*t*m
    H0=5*B+1+t+t*t*l
    L=[(S(h),S(-h),S(0),S(1),-2*t-t*t*m)]
    G=[]
    for j in (0,1):
        da,db,dr,dy,dm=U[2+5*j:7+5*j]
        e,g,r,y,mu=h+t*da,h*(2*j-1)+t*db,t*dr,(-c+t*dy if j else dy),t*dm
        b1=(1-e*e).root(a*h);b2=(1-g*g).root(a*h)
        X=1+2*e+2*g
        E=2*(e-g)+4*b1*b2+2*(g*g-e*e)
        E1=1-2*e-2*e*b2/b1
        E2=-1+2*g-2*g*b1/b2
        q=(1-r*r).root(o)
        s=(1-y*y).root(a*h if j else w)
        d=y+c*(q*X-1);b=s+c*X*r
        D=q+2*t*X-2*c*mu*(d*q+b*r)
        G+=[(B*E1+D).drop(1),(B*E2+D).drop(1),(d*d+b*b-1).drop(1),
            (r-2*c*mu*(d*r-b*q)).drop(1),(t*t*l*s-2*mu*(d*s-b*y)).drop(1 if j else 2),
            (B*E+q*X+t*X*X+t*t*l*y-H0).drop(2)]
        L.append((e,g,r,y,mu))
    return G,L
def roots(deg):
    global N
    N=3
    Q=1+2*u*u
    l=6*(1+u)/Q
    B2=(10-l*(1+c))/2
    r=6*u*w/Q
    U=[S(x) for x in [B2,l,z,-3*(1-u*u)/Q,r,u,-3*u/(c*Q),o,scalar(4),z,-5*c,z]]
    for x in profiles(U)[0]:check(x[0])
    jac=[]
    for j in range(12):
        V=U.copy();V[j]=V[j]+tpow(1)
        jac.append([x[1]-y[1] for x,y in zip(profiles(V)[0],profiles(U)[0])])
    M=matrix(jac).transpose()
    P=M.inv()
    print('Jacobienne',M.det().str(8) if re else M.det())
    for i in range(1,deg+1):
        N=i+2
        U=[S(x.b[:i]+[z]*(N+1-i)) for x in U]
        y=matrix([[x[i]] for x in profiles(U)[0]])
        U=[x-tpow(i)*b for x,b in zip(U,(P*y).entries())]
        for x in profiles(U)[0]:check(x[i])
    return U
class C:
    def __init__(s,r,i=0):s.r,s.i=r if isinstance(r,S) else S(r),i if isinstance(i,S) else S(i)
    def conj(s):return C(s.r,-s.i)
    def __add__(s,b):return C(s.r+b.r,s.i+b.i)
    def __sub__(s,b):return C(s.r-b.r,s.i-b.i)
    def __mul__(s,b):
        if isinstance(b,C):return C(s.r*b.r-s.i*b.i,s.r*b.i+s.i*b.r)
        return C(s.r*b,s.i*b)
    __rmul__=__mul__
def contacts(U):
    for j,(e,g,r,y,mu) in enumerate(profiles(U)[1]):
        d=C(e,(1-e*e).root(a*h));f2=C(g,(1-g*g).root(a*h))
        pent=[C(1),d,f2,f2.conj(),d.conj()]
        for sig in ([1,-1] if j else [1]):
            rot=C((1-r*r).root(o),sig*r)
            Y=C(y,sig*(1-y*y).root(w if j==1 else a*h) if j else 0)
            for i,k in product(range(5),[-1,1]):
                x=[rot*pent[(i+k*j0)%5] for j0 in range(5)]+[Y,C(1)]
                P=Y+(sum(x[:5],C(0))-C(1))*c
                yield j,x,P,mu
def comp(q):return [z for r in q for z in [r.r,r.i]]
def zrow(j,x,P,mu):return [S(1)]+comp([x[i].conj()*x[k] for i,k in pairs]+[P.conj()*v*mu for v in x])
def mats(L,n):return [matrix([[x[j] for x in row] for row in L]) for j in range(n+1)]
def sub(M,I,J):return matrix([[M[i,j] for j in J] for i in I])
def keep(U,I,J):return [sub(M,I,J) for M in U]
def mult(X,Y,r):
    n=min(len(X),len(Y))
    assert r<n
    M=X[0]*Y[r]
    for j in range(1,r+1):M+=X[j]*Y[r-j]
    return M
def solve(U,L):
    inv=U[0].inv()
    X=[]
    for i,B in enumerate(L):
        for j in range(1,i+1):B=B-U[j]*X[i-j]
        X.append(inv*B)
    return X
def normZ(data,deg):
    Z=mats([zrow(*q) for q in data],deg+1)
    J0=J[:31]
    L=sub(Z[0],I,J0).inv()*sub(Z[0],I,range(57))
    for x in (sub(Z[0],range(50),J0)*L-Z[0]).entries():check(x)
    E=matrix([[int(i==j) for j in range(57)] for i in range(57)])
    D=matrix([[L[J0.index(i),j] if i in J0 else z for j in range(57)] for i in range(57)])
    P=matrix([[int(i==j and i in J0) for j in range(57)] for i in range(57)])
    H=[Z[i]*P+Z[i+1]*(E-D) for i in range(deg+1)]
    # t fois la substitution des colonnes centrées
    return H,[E-D,P]+[E*0 for _ in range(max(0,deg-1))]
def lifting(data,deg):
    W,M=normZ(data,deg)
    U=keep(W,A+[6],J)
    b=matrix([[0]]*42+[[-1]])
    x=solve(U,[b]+[b*0 for _ in range(deg)])
    loss=sub(W[0],K,J)*x[0]
    if re:
        assert all(v<-f.arb('0.28') for v in loss.entries())
        print('Déterminant des hauteurs',U[0].det().str(9))
        print('Variations exclues',[v.str(8) for v in loss.entries()])
        return
    print('Déterminant des hauteurs modulo p',U[0].det())
    v=keep(M,range(57),J)
    Y=[mult(v,x,i).entries() for i in range(deg+1)]
    vel=[S(list(row)+[z]*(N-deg)) for row in zip(*Y)]
    H=keep(W,R,FJ)
    print('Déterminant hermitien initial normalisé',H[0].det())
    T=solve(H,keep(W,R,T4))
    # M*(e_{T4}-e_{FJ} T)
    left=keep(M,range(43),T4);right=keep(M,range(43),FJ)
    B=[left[i]-mult(right,T,i) for i in range(deg+1)]
    return keep(W,A,FJ),vel,B
def derivees(U,datum,v):
    t=tpow(1);m,l=U[:2]
    j,x,P,mu=datum
    coef=[C(v[43+2*k],-v[44+2*k]) for k in range(7)]
    weights=[c]*5+[o,-c]
    H=[[S(0) for _ in range(7)] for _ in range(7)]
    nn=sum((e*f for e,f in zip(coef,x)),C(0))
    G=[mu*(weights[i]*(x[i].conj()*nn).i-(P.conj()*x[i]*coef[i]).i) for i in range(7)]
    grad=[S(0)]*7
    val=S(0)
    for k,(i,h) in enumerate(pairs):
        q=x[i].conj()*x[h]
        if h<5:b=(1 if h-i in (1,4) else -1)*(1+4*t+t*t*m)+2*t
        elif h==6:b=(S(1) if i<5 else t*t*l)
        else:b=S(0)
        val+=q.r*b
        b1=C(v[1+2*k],-v[2+2*k])
        qq=q*(b-2*mu*weights[i]*weights[h])
        grad[i]+=qq.i;grad[h]-=qq.i
        H[i][i]-=qq.r;H[h][h]-=qq.r
        H[i][h]+=qq.r;H[h][i]+=qq.r
        xx=(b1*q).i; G[i]+=xx; G[h]-=xx
    for i in range(6):H[6][i]=H[i][6]=-2*weights[i]*(P.conj()*x[i]).i
    H[6][6]=S(0); G[6]=-(P.conj()*nn).r
    for r in grad+[(P.conj()*P).r-1,val+5*t-5*(1+4*t+t*t*m)-1-t-t*t*l]:
        for d in range(8):check(r[d])
    return H,G
def jet(U,datum,v):
    j,x,P,mu=datum
    t=tpow(1)
    H,G=derivees(U,datum,v)
    # Résolution, avec complément de Schur dans le cas singulier
    if j==2:
        vx=solve(mats(H,5),mats([[-e] for e in G],5))
        vel=[S(list(row)+[z]*(N-5))*t*t for row in zip(*(v.entries() for v in vx))]
    else:
        ii=[0,1,2,3,4,6]
        rhs=[[-G[i],-H[i][5]] for i in ii]
        u=solve(mats([[H[i][k] for k in ii] for i in ii],7),mats(rhs,7))
        def pack(i,j):return S([v[i,j] for v in u]+[z]*(N-7))
        B=[pack(i,0) for i in range(6)];C1=[pack(i,1) for i in range(6)]
        h=(H[5][5]+sum(H[5][k]*r for k,r in zip(ii,C1))).drop(2)
        y=(-G[5]-sum(H[5][k]*r for k,r in zip(ii,B)))/h
        vel=[b*t*t+y*d for b,d in zip(B,C1)]
        vel.insert(5,y)
    vel[6]=S(0)
    return [S(0)]+comp([C(0,vel[k]-vel[i])*(x[i].conj()*x[k]) for i,k in pairs])
def toeplitz(W,m):
    r=[]
    for j in range(m):
        for i in range(42):
            row=[]
            for k in range(m):row+=([z]*43 if k>j else W[j-k][i])
            r.append(row)
    return matrix(r).rank()
def main():
    field(True)
    U=roots(1);data=list(contacts(U));lifting(data,0)
    modular()
def modular():
    assert f.fmpz(p).is_prime()
    field(False)
    U=roots(7);data=list(contacts(U));W,v,T= lifting(data,5)
    L=mats([jet(U,q,v) for q in data],5)
    print('Équations stationnaires, hauteurs et contraintes vérifiées sur les 50 branches modulo t^8.')
    D=keep(L,A,range(43))
    F=[matrix([r+s for r,s in zip(W[i].tolist(),mult(D,T,i).tolist())]).tolist() for i in range(6)]
    rr=[toeplitz(F,m) for m in range(1,7)]
    print('Rangs des matrices triangulaires', rr)
    assert rr[-1]>40*6
if __name__=="__main__":main()
