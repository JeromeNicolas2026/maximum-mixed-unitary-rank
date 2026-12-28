"""Optional direct tests for the five-phase extension.
Run python -B b2_extension.py 22 50 3 1,2 for the example with starting rank 22.
The root enclosures and matrix tests use Arb. The global search uses a C
floating-point diagnostic. See README.md for the scope of each calculation.
The final two tests compress the direct evaluation by integer combinations."""
import sys, os, subprocess, tempfile, time

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
from bases5 import *
import numpy as np

PREC = int(sys.argv[5]) if len(sys.argv) > 5 else 640
flint.ctx.prec = max(1000, PREC + 200)
p = int(sys.argv[1])
nb = int(sys.argv[2]) if len(sys.argv) > 2 else DEFAUT[p]
T10 = int(sys.argv[3]) if len(sys.argv) > 3 else 3
LB = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 and sys.argv[4] else []
t = arb(10) ** (-T10)
t0 = time.time()
ok = True
FIN = PREC > 640
fin = lambda a, b: arb(b if FIN else a)  # rayon des boules de solution
PI, S3 = arb.pi(), arb(3).sqrt()


def test(nom, c):
    global ok
    c = bool(c)
    ok &= c
    print(("  ok      " if c else "  ECHEC   ") + nom, flush=True)


PA = [(i, j) for i in range(5) for j in range(i + 1, 5)] + [(5, j) for j in range(5)]
ET = []
for b in ((0, 1, 1, -1, -1), (0, 1, 2, -2, -1)):
    for k in range(5):
        e = [b[(j - k) % 5] % 6 for j in range(5)]
        ET += [e, [-x % 6 for x in e]]
S2_, S3_ = [1, 2, 3, 4, 6, 7, 8, 9, 11, 14, 16, 17, 18, 19], [2, 3, 6, 8, 9, 10, 11, 16, 18, 19]
K1, K2 = (0, 1, 2, 6, 7, 10, 11, 12, 16, 17), (1, 2, 6, 7, 11, 16, 17)
perm = [2, 1, 0, 4, 3, 5]
ix = {q: k for k, q in enumerate(PA)}
F0 = [arb(1 if i == 5 or (j - i) in (1, 4) else -1) for i, j in PA] + [arb(0)] * 15
ch0 = lambda a, b=(0,) * 5: [arb(0)] * 10 + [Q(x) for x in a] + [arb(0)] * 10 + [Q(x, 3) for x in b]
h, el, w0 = ch0((-1, 1, -1, 1, 1), (-1, 1, -1, 1, 1)), ch0((-1, 1, -1, 0, 1), (1, -1, 0, 0, -1)), ch0((0, -3, 0, 0, 0))


def base_sym():
    D, vu = [], set()
    for k in range(30):
        if k in vu:
            continue
        i, j = PA[k % 15]
        a, b = perm[i], perm[j]
        u, s = (ix[a, b], 1) if (a, b) in ix else (ix[b, a], -1)
        u, s = (u, 1) if k < 15 else (u + 15, s)
        vu |= {k, u}
        if u == k and s == -1:
            continue
        e = [arb(0)] * 30
        e[k] = arb(1)
        e[u] = arb(s if u != k else 1)
        D.append(e)
    return [v for v in D if fl(v[13]) == 0]


DD = base_sym()
assert len(DD) == 15
EE = [ch0([int(j == k) for j in range(5)]) for k in range(5)] + [ch0((0,) * 5, [3 * int(j == k) for j in range(5)]) for k in range(3)]
mid = lambda x: x.mid()
th0 = [[PI * k / 3 for k in e] for e in ET]
comb = lambda r, c, V: [a + sum((x * v[i] for x, v in zip(c, V)), arb(0)) for i, a in enumerate(r)]


def EGH(X, th, hess=True):  # energie, gradient, hessienne de Re((a + i sqrt3 b)^* p(z)), z_5 = 1
    E, G, H = arb(0), [arb(0)] * 5, [[arb(0)] * 5 for _ in range(5)]
    for k, (i, j) in enumerate(PA):
        f = th[j] - (th[i] if i < 5 else 0)
        s, c = f.sin(), f.cos()
        a, b = X[k], S3 * X[k + 15]
        e, d = a * c + b * s, b * c - a * s
        E += e
        G[j] = G[j] + d
        if i < 5:
            G[i] = G[i] - d
        if hess:
            H[j][j] = H[j][j] - e
            if i < 5:
                H[i][i] = H[i][i] - e
                H[i][j] = H[i][j] + e
                H[j][i] = H[j][i] + e
    return E, G, H


def kraw(F, x0, r, tours=60):  # F(x) -> (residus, jacobienne analytique) ; boules certifiees
    n = len(x0)
    x = [mid(a) for a in x0]
    for it in range(tours):
        f, J = F(x)
        dx = arb_mat([[mid(a) for a in l] for l in J]).solve(arb_mat([[-mid(a)] for a in f]))
        x = [mid(x[i] + dx[i, 0]) for i in range(n)]
        if max(abs(dx[i, 0]) for i in range(n)) < fin("1e-225", "1e-235"):
            break
    Y = arb_mat([[mid(a) for a in l] for l in F(x)[1]]).inv()
    Y = arb_mat([[mid(Y[i, j]) for j in range(n)] for i in range(n)])
    X = [a + arb(0, 1) * r for a in x]
    K = Y * arb_mat([[a] for a in F(x)[0]])
    I = arb_mat(n, n, [arb(int(i == j)) for i in range(n) for j in range(n)])
    R = (I - Y * arb_mat(F(X)[1])) * arb_mat([[arb(0, 1) * r] for _ in range(n)])
    return all(abs(-K[i, 0] + R[i, 0]) < r for i in range(n)), X


nA, nB = 10, 7


def sys1(x):
    d, A, B = x[:15], [x[15 + 5 * i : 20 + 5 * i] for i in range(nA)], [x[65 + 5 * i : 70 + 5 * i] for i in range(nB)]
    XA = comb(F0, [t * a for a in d], DD)
    XB = [a + t * b + t * t * c for a, b, c in zip(XA, h, w0)]
    n, F, J, eA, eB = 100, [], [], {}, {}
    for S, X, K, dec in (("A", XA, K1, 15), ("B", XB, K2, 65)):
        for i, v in enumerate(K):
            th = A[i] if S == "A" else B[i]
            E, G, H = EGH(X, th)
            LD = [EGH(V, th, False) for V in DD]
            gE = [arb(0)] * n
            for a in range(15):
                gE[a] = t * LD[a][0]
            for l in range(5):
                gE[dec + 5 * i + l] = G[l]
            (eA if S == "A" else eB)[v] = (E, gE)
            for l in range(5):
                r = [arb(0)] * n
                for a in range(15):
                    r[a] = t * LD[a][1][l]
                for m in range(5):
                    r[dec + 5 * i + m] = H[l][m]
                F.append(G[l])
                J.append(r)
    for v in K1[1:]:
        F.append((eA[v][0] - eA[K1[0]][0]) / t)
        J.append([(a - b) / t for a, b in zip(eA[v][1], eA[K1[0]][1])])
    for v in K2[1:]:
        k = K2[0]
        F.append(((eB[v][0] - eA[v][0]) - (eB[k][0] - eA[k][0])) / t**2)
        J.append([((a - b) - (c - e)) / t**2 for a, b, c, e in zip(eB[v][1], eA[v][1], eB[k][1], eA[k][1])])
    return F, J


b1, sol = kraw(sys1, [arb(0)] * 15 + [a for v in K1 for a in th0[v]] + [a for v in K2 for a in th0[v]], fin("1e-190", "1e-215"))
XA = comb(F0, [t * a for a in sol[:15]], DD)
XB = [a + t * b + t * t * c for a, b, c in zip(XA, h, w0)]


def sys2(x):
    T = [x[9 + 5 * i : 14 + 5 * i] for i in range(10)]
    V = [[t * a for a in el]] + [[t * t * a for a in e] for e in EE]
    X = comb(XA, x[:9], V)
    F, J, e = [], [], []
    for i in range(10):
        E, G, H = EGH(X, T[i])
        LD = [EGH(z, T[i], False) for z in V]
        gE = [arb(0)] * 59
        for a in range(9):
            gE[a] = LD[a][0]
        for l in range(5):
            gE[9 + 5 * i + l] = G[l]
        e.append((E, gE))
        for l in range(5):
            r = [arb(0)] * 59
            for a in range(9):
                r[a] = LD[a][1][l]
            for m in range(5):
                r[9 + 5 * i + m] = H[l][m]
            F.append(G[l])
            J.append(r)
    for i in range(1, 10):
        F.append((e[i][0] - e[0][0]) / t**2)
        J.append([(a - b) / t**2 for a, b in zip(e[i][1], e[0][1])])
    return F, J


b2, s2 = kraw(sys2, [Q(14, 9)] + [arb(0)] * 8 + [a for v in S3_ for a in th0[v]], fin("1e-170", "1e-200"))
XC = comb(XA, s2[:9], [[t * a for a in el]] + [[t * t * a for a in e] for e in EE])
print(f"annexe A, t = 10^-{T10} ; base r = {p}")
test(f"trois familles X1, X2, X3 de meme partie quadratique, solutions exactes (Krawczyk, dimensions 100 et 59), a(t) = {s2[0].str(8, radius=False)}", b1 and b2 and s2[0] > 1)
im = lambda v: next(u for u in range(20) if ET[u] == [ET[v][perm[j]] for j in range(5)])
test("la reflexion propage les egalites aux listes completes", {x for v in K1 for x in (v, im(v))} == set(range(20)) and {x for v in K2 for x in (v, im(v))} == set(S2_))


def crit(X, th, r=fin("1e-160", "1e-190")):
    b, V = kraw(lambda y: EGH(X, y)[1:], th, r)
    assert b
    return V


et = {S: [crit(X, th0[v]) for v in range(20)] for S, X in (("A", XA), ("B", XB), ("C", XC))}
H_ = {S: [EGH(X, et[S][v], False)[0] for v in range(20)] for S, X in (("A", XA), ("B", XB), ("C", XC))}
# ---------- donnees de la base
BA = base(p, nb)
PR, J3 = BA.profils, BA.J
v_, mu_ = BA.v, BA.mu
test(f"{BA.nom}, F = {BA.nomF}, J = {J3} : parametres exacts", BA.certifie)
cx = lambda X: [acb(X[10 + k], S3 * X[25 + k]) for k in range(5)]
ro = [acb(1, t * a / 10) / acb(1, -t * a / 10) for a in (10, 20, -25)]
FT = [[ro[a] * z for z in cx(X)] for a, X in enumerate((XA, XB, XC))]
Bg = acb_mat([[acb(1), v_[j], acb(mu_[j])] for j in J3]).solve(acb_mat(FT))
g = [Bg[2, k] for k in range(5)]
f = {j: [Bg[0, k] + v_[j] * Bg[1, k] + mu_[j] * Bg[2, k] for k in range(5)] for j in PR}
test("g sans entree nulle", all(abs(z) > 0 for z in g))
print("      ecarts des champs a (1,...,1) :", {j: "%.2g" % max(fl(abs(z - 1)) for z in f[j]) for j in PR}, "; |g| :", ["%.2g" % fl(abs(z)) for z in g])
temporary = tempfile.TemporaryDirectory()
exe = os.path.join(temporary.name, "r5")
subprocess.run(["gcc", "-O2", "-o", exe, ICI + "/recherche_tore5.c", "-lm"], check=True)


def recherche(Uc, fc, C, b, R=0.04):
    e = " ".join(repr(x) for x in [fl(z.real) for z in Uc] + [fl(z.imag) for z in Uc] + [fl(z.real) for z in fc] + [fl(z.imag) for z in fc]) + f" {len(C)} {R} {b!r} " + " ".join(repr(fl(x)) for c in C for x in c)
    r = subprocess.run([exe], input=e, capture_output=True, text=True)
    return r.returncode == 0, r.stdout.strip()


Uc = [acb(XA[k], S3 * XA[k + 15]) for k in range(10)]
L = {}
for S, X, att, a in (("A", XA, list(range(20)), 0), ("B", XB, S2_, 1), ("C", XC, S3_, 2)):
    j = J3[a]
    hs = H_[S]
    hor = [v for v in range(20) if v not in att]
    ega = all(abs(hs[v] - hs[att[0]]) < arb("1e-140") for v in att)
    bas = all(hs[v] < hs[att[0]] for v in hor)
    ec = min([hs[att[0]] - hs[v] for v in hor], key=fl).str(4, radius=False) if hor else "-"
    b_, txt = recherche(Uc, cx(X), et[S], fl(hs[att[0]]) - 1e-7)
    test(f"profil {j} : exactement {len(att)} maximiseurs, ecart aux autres {ec} ; {txt.split(',')[0]}", ega and bas and b_)
    L[j] = [[ro[a] * acb(x.cos(), x.sin()) for x in et[S][v]] for v in att]
for j in PR:
    if j in J3:
        continue
    X = list(XA)
    for k in range(5):
        X[10 + k] = f[j][k].real
        X[25 + k] = f[j][k].imag / S3
    C, H = [], []
    fc = np.array([complex(fl(z.real), fl(z.imag)) for z in f[j]])
    Un = np.array([complex(fl(z.real), fl(z.imag)) for z in Uc])
    I = [i for i, _ in PA[:10]]
    Jn = [k for _, k in PA[:10]]
    pas = 0.12 / max(1.0, np.abs(fc).max() / 3)
    for v in range(20):
        a = np.array([fl(x) for x in et["A"][v]])
        for _ in range(20000):
            z = np.exp(1j * a)
            q = np.conj(Un) * np.conj(z[I]) * z[Jn]
            G = -(np.conj(fc) * z).imag
            np.subtract.at(G, Jn, q.imag)
            np.add.at(G, I, q.imag)
            a = a + pas * G
            if np.abs(G).max() < 1e-12 * max(1.0, np.abs(fc).max()):
                break
        try:
            c = crit(X, [arb(x) for x in a], fin("1e-60", "1e-180"))
        except Exception:
            continue
        if not any(max(abs(np.exp(1j * fl(x)) - np.exp(1j * fl(y))) for x, y in zip(c, d_)) < 1e-6 for d_ in C):
            C.append(c)
            H.append(EGH(X, c, False)[0])
    od = sorted(range(len(C)), key=lambda k: -fl(H[k]))
    ref = H[od[0]]
    top = [k for k in od if fl(ref - H[k]) < 5e-4]
    b_, txt = recherche(Uc, f[j], [C[k] for k in top], fl(ref) - 1e-7)
    gagn = [k for k in od if not H[k] < max((H[q] for q in od), key=lambda z: (z - ref).mid())]
    L[j] = [[acb(x.cos(), x.sin()) for x in C[k]] for k in gagn]
    test(f"profil {j} : liste finie, {len(gagn)} maximiseur(s) parmi {len(C)} points critiques ; {txt.split(',')[0]}", b_ and len(gagn) >= 1)
print(f"      listes : {time.time() - t0:.0f} s", flush=True)
rng = np.random.default_rng(1)
co = lambda V: [x.conjugate() for x in V]


def plein(G):  # borne de ||I - Y G||, Y inverse approchee
    n = G.nrows()
    ty = type(G)
    m_ = (lambda x: acb(x.real.mid(), x.imag.mid())) if ty is acb_mat else (lambda x: x.mid())
    A = ty(n, n, [m_(x) for x in G.entries()])
    try:
        Y = A.inv()
    except ZeroDivisionError:
        return arb("inf")
    Y = ty(n, n, [m_(x) for x in Y.entries()])
    E = Y * G
    del Y, A
    s = arb(0)
    for i in range(n):
        r = arb(0)
        for k in range(n):
            r += abs(E[i, k] - (1 if i == k else 0))
        s = r if not fl(r) == fl(r) or fl(r) > fl(s) else s
    return s


class Comp:  # G = somme R_lot M_lot, R entiers aleatoires ; rang(G) <= rang(M)
    def __init__(s, n):
        s.n, s.G, s.T, s.nb = n, acb_mat(n, n), [], 0

    def aj(s, r):
        s.T.append(r)
        s.nb += 1
        if len(s.T) == 200:
            s.vide()

    def vide(s):
        if s.T:
            s.G = s.G + acb_mat([[acb(int(a)) for a in l] for l in rng.integers(-9, 10, (s.n, len(s.T)))]) * acb_mat(s.T)
            s.T = []


norme = lambda z: float(z.upper())
tr = [acb_mat([[FT[a][k] for k in T] for a in range(3)]).det() for T in combinations(range(5), 3)]
test("partie 1 : les trois champs distingues sont independants sur C", any(abs(x) > 0 for x in tr))
Cp = Comp(50)
for j in J3:
    D = [[a - b for a, b in zip(z, L[j][0])] for z in L[j][1:]]
    D9 = arb_mat([[x.real for x in z] + [x.imag for x in z] for z in D])
    G9 = arb_mat([[arb(int(a)) for a in l] for l in rng.integers(-9, 10, (9, len(D)))]) * D9 * arb_mat([[arb(int(a)) for a in l] for l in rng.integers(-9, 10, (10, 9))])
    test(f"partie 1, profil {j} : les differences engendrent l'hyperplan reel de dimension neuf", abs(G9.det()) > 0 and all(abs(sum((a.conjugate() * b for a, b in zip(f[j], z)), acb(0)).imag) < arb("1e-140") for z in L[j]))
    for x in D:
        for y in D:
            xb, yb = co(x), co(y)
            Cp.aj([xb[a] * y[b] for a in range(5) for b in range(5)] + [x[a] * yb[b] for a in range(5) for b in range(5)])
Cp.vide()
n50 = plein(Cp.G)
test(f"partie 2 (deux groupes nouveaux) : rang 50 sur les produits de differences, ||I - Y G|| <= {norme(n50):.0e}", n50 < 1)
C4 = Comp(40)
for j in J3:

    def r40(z):
        zb, ga = co(z), [acb(1), v_[j]]
        gb = co(ga)
        return [zb[a] * z[b] for a in range(5) for b in range(5) if a != b] + [gb[c] * z[a] for c in (0, 1) for a in range(5)] + [ga[c] * zb[a] for c in (0, 1) for a in range(5)]

    r0 = r40(L[j][0])
    for z in L[j][1:]:
        C4.aj([a - b for a, b in zip(r40(z), r0)])
C4.vide()
n40 = plein(C4.G)
test(f"partie 3 : rang 40 ({C4.nb} lignes), ||I - Y G|| <= {norme(n40):.0e}", n40 < 1)
nn = 20 + 10 * p
Cb = Comp(nn)
nbc = 0
for j in J3:
    W = [m for pr, m in BA.mots if pr == j]
    tours = max(3, 420 // len(W) + 1)
    for m in W:
        for rep in range(tours):
            dec = [int(rng.choice(x)) for x in BA.symetries(m)]
            be = BA.contact(j, m, dec)
            bb = co(be)
            nbc += 1
            z0 = L[j][0]
            zb0 = co(z0)
            r0 = [zb0[a] * z0[b] for a in range(5) for b in range(5) if a != b]
            for z in [L[j][k] for k in rng.permutation(np.arange(1, len(L[j])))[:9]]:
                zb = co(z)
                d = [a - b for a, b in zip(z, z0)]
                db = co(d)
                Cb.aj([a - b for a, b in zip([zb[a] * z[b] for a in range(5) for b in range(5) if a != b], r0)] + [x * y for x in bb for y in d] + [x * y for x in be for y in db])
Cb.vide()
nb_ = plein(Cb.G)
test(f"bloc d'un groupe nouveau : {Cb.nb} differences issues de {nbc} contacts (beta, z), rang {nn} = 20 + 10 p, ||I - Y G|| <= {norme(nb_):.0e}, sans le lemme 7.2", nb_ < 1)
dr = lambda r: r * r - r - 1
test(f"d_p + b (20 + 10 p) + 50 b (b-1)/2 = d_(p+5b) (identite verifiee pour b <= 200), ici d_{p + 5} = {dr(p + 5)}, d_{p + 10} = {dr(p + 10)}", all(dr(p) + b * nn + 25 * b * (b - 1) == dr(p + 5 * b) for b in range(1, 201)))
print(f"      blocs : {time.time() - t0:.0f} s", flush=True)
# ---------- test direct sur des points de A
for b in LB:
    t1 = time.time()
    flint.ctx.prec = max(1000, PREC + 200)
    r = p + 5 * b
    nc, d = r * r - r + 1, dr(r)
    N = d + 350 + 150 * b
    I, Jc = np.triu_indices(r, 1)
    lig, vus = [], set()
    ordre = []
    while len(lig) < N:
        if not ordre:
            ordre = [int(x) for x in rng.permutation(len(BA.mots))]
        pr, m = BA.mots[ordre.pop()]
        dec = tuple(int(rng.choice(x)) for x in BA.symetries(m))
        ch = tuple(int(rng.integers(len(L[pr]))) for _ in range(b))
        if (m, dec, ch) in vus:
            continue
        vus.add((m, dec, ch))
        lig.append((pr, m, dec, ch))
    flint.ctx.prec = PREC
    G = arb_mat(d, d)
    col = rng.permutation(nc)[:d]  # on ote deux colonnes au hasard, puis on melange
    # colonnes : 1, Re, Im ; on compresse aussi les colonnes par une matrice entiere creuse (chaque colonne gardee + les deux otees)
    ot = [int(x) for x in np.setdiff1d(np.arange(nc), col)]
    cmb = rng.integers(-9, 10, (2, d))
    lot = 256
    for q0 in range(0, N, lot):
        M = []
        for pr, m, dec, ch in lig[q0 : q0 + lot]:
            x = BA.contact(pr, m, list(dec)) + [z for c in ch for z in L[pr][c]]
            xb = co(x)
            pq = [xb[i] * x[j] for i, j in zip(I, Jc)]
            li = [arb(1)] + [z.real for z in pq] + [z.imag for z in pq]
            M.append([li[c] + int(cmb[0, k]) * li[ot[0]] + int(cmb[1, k]) * li[ot[1]] for k, c in enumerate(col)])
        G = G + arb_mat([[arb(int(a)) for a in l] for l in rng.integers(-9, 10, (d, len(M)))]) * arb_mat(M)
        del M
    n_ = plein(G)
    test(f"DIRECT b = {b}, r = {r} : {N} points de A tires au hasard, mineur {d} x {d} (sur {nc} colonnes) non nul, ||I - Y G|| <= {norme(n_):.0e} : e(A) >= {d} = d_{r}", n_ < 1)
    print(f"      ({time.time() - t1:.0f} s)", flush=True)
print("BILAN b2_extension :", "TOUT EST CONFORME" if ok else "AU MOINS UN ECHEC", f"({time.time() - t0:.0f} s)")
sys.exit(0 if ok else 1)
