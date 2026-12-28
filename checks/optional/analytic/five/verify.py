"""Finite calculations for a pentagon and three fields. Requires only SymPy."""
from itertools import combinations
from sympy import Matrix, Rational as Q, diag, eye, ones, zeros

if not __debug__:
    raise RuntimeError("Run Python without -O so that all assertions are active.")

# Real coordinates use the basis 1, i sqrt(3). A sixth, fixed entry z_5=1
# turns each of the five field entries into a pair.
pairs = list(combinations(range(5), 2)) + [(5, j) for j in range(5)]
G = Matrix([[int(k == j)-int(k == i) for k in range(5)] for i,j in pairs])
r = Q(1,2)
roots = [(1,0), (r,r), (-r,r), (-1,0), (-r,-r), (r,-r)]
states = []
for word in ([0,1,1,-1,-1], [0,1,2,-2,-1]):
    for k in range(5):
        for sign in [1,-1]:
            e = [sign*word[(j-k)%5] for j in range(5)] + [0]
            states.append([roots[(e[j]-e[i])%6] for i,j in pairs])
coords = [row[-5:] for row in states]
assert len(set(tuple(row) for row in coords)) == 20
assert [(sum(x for x,y in row), sum(y for x,y in row)) for row in coords] == [(3,0)]*10+[(1,0)]*10
F = Matrix([1 if (j-i)%5 in [1,4] else -1 for i,j in pairs[:10]]+[1]*5+[0]*15)
R = Matrix([[x for x,y in row]+[3*y for x,y in row] for row in states])
assert R*F == 6*ones(20,1)

field_cols = [10,11,12,13,14,25,26,27,28,29]
internal_cols = [j for j in range(30) if j not in field_cols]
E = eye(30)[:,field_cols]
def field(re, im):
    return E*Matrix(re+im)

# J is minus the angular Hessian and C is the Hessian of the critical value.
Hess = []
for index, row in enumerate(states):
    x = Matrix([u for u,v in row])
    y = Matrix([v for u,v in row])
    A = diag(*x).row_join(diag(*(3*y)))
    B = (-diag(*y)).row_join(diag(*x))
    Z = G.T*B
    J = G.T*diag(*(A*F))*G
    assert Z*F == zeros(5,1)
    assert ones(1,15)*A == R[index,:]
    minors = [J[:k,:k].det() for k in range(1,6)]
    assert all(v > 0 for v in minors)
    H = 3*Z.T*J.inv()*Z
    assert H == H.T
    Hess.append(H)
    chi = (ones(1,5)*H[10:15,10:15]*ones(5,1))[0]
    assert chi == (5 if index < 10 else 3)
    if index in [0,10]:
        assert J.inv()*y[10:15,:]*3 == Matrix([0,1,4,-4,-1] if index==0 else [0,0,3,-3,0])
        print("Minors and radial response", index, minors, chi)

def C(x):
    return Matrix.vstack(*(x.T*H for H in Hess))
def quad(x):
    return C(x)*x/2
def delta(M, indices):
    return Matrix.vstack(*(M[j,:]-M[indices[0],:] for j in indices[1:]))

h = field([-1,1,-1,1,1], [Q(x,3) for x in [-1,1,-1,1,1]])
ell = field([-1,1,-1,0,1], [Q(x,3) for x in [1,-1,0,0,-1]])
wp = field([0,1,0,0,0], [0]*5)
w = -3*wp
S1 = list(range(20))
S2 = [1,2,3,4,6,7,8,9,11,14,16,17,18,19]
S3 = [2,3,6,8,9,10,11,16,18,19]
def top(y):
    val = list(R*y)
    return [j for j in S1 if val[j]==max(val)]
assert top(h)==S2 and top(ell)==S3
print("First-order winners",S2,S3)

# Signed permutation of pair coordinates under reflection.
rho = [2,1,0,4,3,5]
perm = [coords.index([row[k] for k in rho[:5]]) for row in coords]
K1 = [0,1,2,6,7,10,11,12,16,17]
K2 = [1,2,6,7,11,16,17]
for K,S in [(K1,S1),(K2,S2)]:
    assert sorted(K+[perm[j] for j in K]) == S
P = zeros(30)
for k in range(30):
    i,j = (rho[l] for l in pairs[k%15])
    rev = i != 5 and i > j
    if rev:
        i,j = j,i
    m = pairs.index((i,j))+15*(k//15)
    P[m,k] = -1 if rev and k>=15 else 1
assert P*P == eye(30) and R*P == R[perm,:]
assert all(P*x == x for x in [F,h,wp])
Dcols = []
for j in range(30):
    m = next(i for i in range(30) if P[i,j])
    if m > j:
        Dcols.append(eye(30)[:,j]+P[:,j])
    elif m == j and P[j,j] == 1:
        Dcols.append(eye(30)[:,j])
assert len(Dcols) == 16
D = Matrix.hstack(*(c for c in Dcols if not c[13]))
assert P*D == D and D.shape == (30,15)

M1 = delta(R*D,K1).col_join(delta(C(h)*D,K2))
assert M1.det() == -648
d = -D*M1.inv()*zeros(9,1).col_join(delta(quad(h)+R*w,K2))
dp = -D*M1.inv()*zeros(9,1).col_join(delta(R*wp,K2))
M2 = delta((R*E[:,:8]).row_join(quad(ell)),S3)
assert M2.det() == Q(81,16)
def amp(y):
    return -(M2.inv()*delta(C(ell)*y,S3))[8]
a, ap = amp(d), amp(dp)
assert a == Q(14,9) and ap == -Q(10,3)
print("Determinants",M1.det(),M2.det())
print("Amplitude and derivative",a,ap)

# Small certificates in Appendix A.5. Letter indices start at zero.
av,ms=(R[::2,:]+R[1::2,:])/2,(R[::2,:]-R[1::2,:])/2
avdiff=delta(av,list(range(10)))
assert avdiff[:,:9].det()==-Q(3,256)
assert ms[:,15:25].det()==-Q(59049,512)
J8=[1,2,3,4,6,7,8,9]
def four(y): return y[8,:]+y[19,:]-y[9,:]-y[18,:]
assert four(R*E)==zeros(1,10)
for S,z,k,minor,rise in [(S2,h,1,Q(81,16),2),(S3,ell,a,-Q(81,4),Q(3,4))]:
    assert delta(R*E,S)[:8,J8].det()==minor
    assert four(quad(z))[0]==rise
    assert four(C(d+k*z)*z)[0]==k*rise
# Four directions in the right kernel of the first list, and four in
# the left kernel of the second field matrix.
X=zeros(30,4)
for col,j in enumerate((9,10,11,13)): X[j,col]=1
X[:9,:]=-avdiff[:,:9].inv()*avdiff*X
assert delta(R,S1)*X==zeros(19,4)
A=delta(R*E,S2)
L=-(A[8:12,J8]*A[:8,J8].inv())
L=L.row_join(eye(4)).row_join(zeros(4,1))
assert L*A==zeros(4,10)
M4=L*delta(C(h),S2)*X
assert 9*M4==Matrix([[0,96,0,-72],[20,-8,-52,24],[20,64,-124,24],[20,-32,-124,72]])
assert M4.det()==-Q(40960,81)

def two_lists(U,V):
    A = delta(U,S1)
    B = delta(V,S2)
    return A[:,internal_cols].row_join(A*E).row_join(zeros(19,10)).col_join(
           B[:,internal_cols].row_join(zeros(13,10)).row_join(B*E))
def check(name, N0, N1, target):
    block = N0.row_join(zeros(*N0.shape)).col_join(N1.row_join(N0))
    def rank(M):
        return M.to_DM().to_field().clear_denoms(convert=True)[1].rank()
    ranks = rank(N0),rank(block)
    assert ranks == target
    print(name, *ranks)
assert delta(R*E,S1).rank()==9
check("Two lists",two_lists(R,R),two_lists(C(d),C(d+h)),(27,58))
check("Field 2",delta(R*E,S2),delta(C(d+h)*E,S2),(8,17))
check("Field 3",delta(R*E,S3),delta(C(d+a*ell)*E,S3),(8,17))

# The four real directions after quotienting by the common scale
# and the five independent coordinate rotations. For i*h and i*k
# we divide by sqrt(3), since imaginary coordinates use that unit.
from sympy import symbols, expand
p2,p3 = symbols("p_2 p_3")
assert d[10:15,:] == Matrix([Q(5,3),-Q(13,12),Q(5,3),0,0])
assert dp[10:15,:] == Matrix([-Q(5,2),Q(5,4),-Q(5,2),0,0])
ih = -h[25:30,:]
ik = -a*ell[25:30,:]
g_t = d[10:15,:]+p2*h[10:15,:]+p3*a*ell[10:15,:]
g_s = dp[10:15,:]+p3*ap*ell[10:15,:]
V = Matrix.hstack(ones(5,1),ih,ik,g_t,g_s)
assert V[0,2]!=V[2,2] and all(V[0,j]==V[2,j] for j in (0,1,3,4))
assert ih[0]!=ih[1] and ih[1]==ih[3]==ih[4]
M = (V[[1,3],[3,4]] - Matrix.vstack(V[4,3:5],V[4,3:5])).applyfunc(expand)
assert M==Matrix([[-Q(13,12),Q(5,4)],[-Q(14,9)*p3,Q(10,3)*p3]])
assert M.det()==-Q(5,3)*p3
assert V.det().expand().coeff(p3)!=0 and V.det().expand()==V.det().expand().coeff(p3)*p3
print("Final two-coordinate determinant",M.det())
print("Five real columns with scaled imaginary directions",V.det().expand())

# Elementary identities in the global bound, represented over Q[sqrt(5)].
from sympy import sqrt, symbols, expand, cancel, binomial
phi = (1+sqrt(5))/2
lam = (5-sqrt(5))/10
mu = 1-lam
B0 = Matrix([[0,1,phi],[0,-1,phi],[phi,0,1],[1,phi,0],[-1,phi,0],[-phi,0,1]])
assert ((lam*B0.T*B0).applyfunc(expand)) == 2*eye(3)
S = (sqrt(5)*(lam*B0*B0.T-eye(6))).applyfunc(expand)
assert S*S==5*eye(6)
assert S[0,1:]==ones(1,5)
assert [S[i+1,j+1] for i,j in pairs[:10]]==list(F[:10,:])
X,Y,Z = symbols("X Y Z")
def moment(m):
    return sum(2*binomial(2*m,2*a)*(lam*x)**a*(mu*y)**(m-a)
               for x,y in [(X,Y),(Y,Z),(Z,X)] for a in range(m+1))
T = X+Y+Z
assert expand(moment(1)-2*T)==0
assert expand(moment(2)-Q(6,5)*T**2)==0
assert expand(15*moment(4)-28*T*moment(3)+14*T**4)==0
a,b,t = (1-2/sqrt(5))/3, (1+2/sqrt(5))/3, (12*sqrt(5)-15)/11
assert [expand(3*a**k+3*b**k) for k in range(1,4)]==[2,Q(6,5),Q(34,45)]
assert expand((1+t*b)**2*(1-b)-(1+t*a)**2*(1-a))==0
assert cancel((2+2*t/5)*(3/(1+t*a)+3/(1+t*b))-6-12/sqrt(5))==0
print("Icosahedral moments and equality parameters verified")
