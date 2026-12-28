"""Common chain model for a fixed positive parameter, including rank 22."""
from mu_lib import *
import chaines_base as CB
from itertools import product, combinations
class Chaine:
    def __init__(s, p, d):
        s.p, s.d = p, d; s.r22 = p == 22; s.mot = "1112111" if p == 22 else CB.ORDRE[p]; s.pen = () if p == 22 else CB.PENTA[p]; s.star = s.mot.count("*"); s.types = (1, 2) if p == 22 else (1, 2, 3); s.NB = {t: s.mot.count(str(t)) for t in s.types}
        s.gag = [(2, 0), (3, 0), (2, 1), (4, 0), (3, 1), (4, 1), (6, 1)] if p == 22 else list(CB.PROF); s.tous = list(product(*[range(s.NB[t]+1) for t in s.types])); s.np = 6 if p == 22 else 8
    def centre(s):
        if not s.r22: c = CB.centre(); return [c[k] for k in CB.NOMS]
        x = Q(1, 8); pol = [5*x+21, arb(1)]
        for j in (2, 3, 4, 5, 7): pol = [(pol[i-1] if i else arb(0))-(pol[i]*(x+j) if i < len(pol) else arb(0)) for i in range(len(pol)+1)]
        return [(-pol[0]/5).sqrt(), pol[2], pol[3], pol[4], arb(1), arb(1)]
    def coef(s, th):
        d = s.d
        if not s.r22: o = CB.coef(s.p, th, d); o["taut"] = {t: o["tau"] for t in s.types}; o["gt"] = {t: o["g"] for t in s.types}; return o
        c, U2, U3, U4, S2, B2 = th; D0, A0 = U4*Q(3, 5), U3*Q(1, 10); o = dict(d=d, c=c, rho=None, q=0, lam={1: arb(1), 2: S2}, eta=d*(3+D0*d*d).sqrt(), A0=A0, z=A0*d**4, w={}, B={}, pen=(), taut={}, gt={})
        for t, r in ((1, Q(1, 64)), (2, Q(1, 32))): o["w"][t] = (1+r)/3; ta = o["taut"][t] = r/o["w"][t]; o["gt"][t] = ((3-ta)*(1+ta)).sqrt()
        r = Q(1, 64); a = 1+r; ta = o["taut"][1]; G = (a**3-r**3)/6; J = Q(9, 40)*(a**5-r**5)+o["w"][1]*ta*(1+ta)/2*(3*G-Q(3, 2)*r*r)**2; o["B"] = {1: 1-3*G*d*d+c*d**3+(-(U2)/10-D0*G-J)*d**4, 2: B2}; return o
    def groupes(s, pr): return [(t, e, n) for t, k in zip(s.types, pr) for e, n in (("A", k), ("D", s.NB[t]-k))]
    def inconnues(s, pr): return [(t, e) for t, e, n in s.groupes(pr) if n and (t in s.pen or e == "D")]
    def depart(s, pr, o):
        Y = arb(0)
        for t, e, n in s.groupes(pr): Y += n*val(o["lam"][t])*(val(o["w"][t])*(3 if e == "A" else val(o["taut"][t])) if t not in s.pen else (Q(3, 2) if e == "A" else Q(1, 2)))
        v = [(Y+(val(o["rho"]) if s.star else 0)).mid()]
        for t, e in s.inconnues(pr): v += [(arb.pi()/3).mid(), ((arb.pi() if e == "A" else 2*arb.pi())/3).mid()] if t in s.pen else [val(o["taut"][t]).mid()]
        return v
    def e(s, o, t, y): ta, g = o["taut"][t], o["gt"][t]; return ((1-ta)*(y*y-3)+g*(3-y)*((3-y)*(1+y)).sqrt())/(4*ta)
    def de(s, o, t, y): ta, g = o["taut"][t], o["gt"][t]; return y*((1-ta)-g*((3-y)/(1+y)).sqrt())/(2*ta)
    def profil(s, o, pr, v):                                      # equations, hauteur, donnees
        X = v[0]; fx, f1 = CB.f01(o, X); et = o["eta"]; H2 = f1*f1+et*et*X*X; H = H2.sqrt(); rac = lambda R: (H2-et*et*R*R).sqrt(); eq = []; som = -(et*X/H).asin(); h = fx-X*f1/2; i = 1; R_, F = {}, {}
        for t, e, n in s.groupes(pr):
            if not n: continue
            lw = o["lam"][t]*o["w"][t]
            if t in s.pen: a, b = v[i], v[i+1]; i += 2; E, L, Ea, Eb, La, Lb = CB.penta(a, b); R = lw*L; r = rac(R); eq += [o["B"][t]*Ea+r*La, o["B"][t]*Eb+r*Lb]; F[t, e] = (a, b)
            elif e == "A": R = lw*3; E = Q(3, 2)*(1-o["taut"][t])/o["taut"][t]; F[t, e] = arb(3)
            else: y = v[i]; i += 1; R = lw*y; eq.append(o["B"][t]*s.de(o, t, y)+rac(R)); E = s.e(o, t, y); F[t, e] = y
            som = som+(et*R/H).asin()*n; h = h+R*rac(R)*n/2+lw*o["B"][t]*E*n; R_[t, e] = R
        if s.star: som = som+(et*o["rho"]/H).asin(); h = h+o["rho"]*rac(o["rho"])/2; R_["*"] = o["rho"]
        return [som/et]+eq, h, dict(X=X, H=H, R=R_, F=F, f1=f1)
    def systeme(s):
        ta = [1+sum(2 if t in s.pen else 1 for t, e in s.inconnues(pr)) for pr in s.gag]
        def F(v):
            o = s.coef(v[:s.np]); i = s.np; eq, hs = [], []
            for pr, n in zip(s.gag, ta): e, h, _ = s.profil(o, pr, v[i:i+n]); i += n; eq += e; hs.append(h)
            return eq+[(h-hs[0])/s.d**4 for h in hs[1:]]
        return F, ta
    def parametres(s, rayon):                                     # solution exacte : (vrai, theta, {profil: inconnues})
        th = s.centre(); F, ta = s.systeme(); o = s.coef(th); v = list(th)
        for pr in s.gag: v += newton(lambda y: s.profil(o, pr, y)[0], s.depart(pr, o))
        v = newton(F, v); bon, V = krawczyk(F, v, rayon); s.th = V[:s.np]; s.o = s.coef(s.th); s.sol = {}; i = s.np
        for pr, n in zip(s.gag, ta): s.sol[pr] = V[i:i+n]; i += n
        s.C = {pr: s.profil(s.o, pr, s.sol[pr]) for pr in s.gag}; return bon, len(v)
    def autres(s, rayon):                                         # tous les autres profils : hauteurs certifiees
        bon = True
        for pr in s.tous:
            if pr in s.C: continue
            F = lambda y: s.profil(s.o, pr, y)[0]; b, V = krawczyk(F, newton(F, s.depart(pr, s.o)), rayon); bon &= b; s.sol[pr] = V; s.C[pr] = s.profil(s.o, pr, V)
        return bon
    def mots(s):
        num = [i for i, c in enumerate(s.mot) if c != "*"]; M = []
        for pr in s.gag:
            for A in product(*[list(combinations([i for i in num if s.mot[i] == str(t)], k)) for t, k in zip(s.types, pr)]): z = set(sum(A, ())); M.append((pr, "".join("*" if c == "*" else "A" if i in z else "D" for i, c in enumerate(s.mot))))
        return M
    def sym(s, c, l): return [0] if c == "*" else list(range(10)) if int(c) in s.pen else list(range(3)) if l == "D" else [0]
    def contact(s, pr, m, dec):                                   # phases completes, premiere coordonnee 1
        d = s.C[pr][2]; X, H, et, dl = d["X"], d["H"], s.o["eta"], s.d; P = dl*(dl*s.o["c"]-X*X); S = acb(P, (X*X-P*P).sqrt()); ph = -(et*X/H).asin(); b = [acb(1)]; ex = lambda a: acb(a.cos(), a.sin())
        for c, l, k in zip(s.mot, m, dec):
            R = d["R"]["*" if c == "*" else (int(c), l)]; al = (et*R/H).asin(); r = S/X*ex(ph+al); ph = ph+2*al
            if c == "*": b.append(r); continue
            F = d["F"][int(c), l]
            if int(c) in s.pen: v, w = ex(F[0]), ex(F[1]); f = [acb(1), v, w, w.conjugate(), v.conjugate()]; f = [f[(a-k % 5) % 5] for a in range(5)] if k < 5 else [f[(-(a-k % 5)) % 5] for a in range(5)]
            else: co = (F-1)/2; v = acb(1) if l == "A" else acb(co, (1-co*co).sqrt()); f = [acb(1), v, v.conjugate()]; f = [f[(a-k) % 3] for a in range(3)]
            b += [r*z for z in f]
        return b, S
    def poids(s): w = [arb(0)]; [w.extend([s.o["rho"]] if c == "*" else [s.o["lam"][int(c)]*s.o["w"][int(c)]]*(5 if int(c) in s.pen else 3)) for c in s.mot]; return w
    def energie(s, b):                                            # (4.3) en coordonnees d'origine, et la contrainte Re S + delta X^2 - delta^2 c
        o = s.o; w = s.poids(); k, L, E = 1, [], arb(0)
        for c in s.mot:
            n = 1 if c == "*" else 5 if int(c) in s.pen else 3; z = b[k:k+n]; L.append(sum((x*y for x, y in zip(z, w[k:k+n])), acb(0))); k += n
            if c == "*": continue
            t = int(c); cy = lambda a: sum((z[i].conjugate()*z[(i+a) % n] for i in range(n)), acb(0)); ta = o["taut"][t]; r = cy(1)
            E += o["lam"][t]*o["w"][t]*o["B"][t]*((r-cy(2)).real if n == 5 else ((1-ta)*r.real+o["gt"][t]*r.imag)/(2*ta))
        S = sum(L, acb(0)); A, cu = arb(0), acb(0)
        for l in L: A += (cu.conjugate()*l).imag; cu += l
        X2 = S.real*S.real+S.imag*S.imag; return E+(b[0].conjugate()*S).imag+o["eta"]*A+o["z"]*X2, (b[0].conjugate()*S).real+s.d*X2-s.d*s.d*o["c"], S
