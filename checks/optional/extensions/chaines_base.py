"""Chain equations in ball arithmetic, including the starting examples at ranks 25 and 26."""
from mu_lib import *
ORDRE = {25: "12131121", 26: "12131*121", 27: "12131121", 28: "12131*121", 29: "12131121"}; PENTA = {25: (), 26: (), 27: (3,), 28: (3,), 29: (2,)}
PROF = [(3, 1, 1), (3, 1, 0), (2, 1, 1), (2, 1, 0), (3, 2, 0), (3, 0, 0), (2, 2, 0), (4, 0, 0), (5, 2, 1)]; T3 = Q(3, 8); NB = {1: 5, 2: 2, 3: 1}
def centre():                                                     # valeurs initiales des huit parametres, recalculees
    a, b, c = 324864, 972832, -1107927; x = (-arb(b)+(arb(b)*b-4*arb(a)*c).sqrt())/(2*a); kap = -3*(21632*x*x+109232*x+139035)/(64*(32*x+47)); U6 = -10395*(24*x+79)/(16384*(32*x+47))
    # Q_0(u) = A(u) b(u) developpe en puissances de Y = x+u
    pol = [arb(1)]
    for r in (Q(5, 2), arb(3), Q(7, 2), arb(4)): pol = [(pol[i-1] if i > 0 else arb(0))-(pol[i]*(r+x) if i < len(pol) else arb(0)) for i in range(len(pol)+1)]     # en Y : facteurs Y - (x+r)
    b2 = [kap-(6*x+13)*x+x*x, (6*x+13)-2*x, arb(1)]; q = [arb(0)]*7                    # b(u) avec u = Y-x
    for i, p in enumerate(pol):
        for k, z in enumerate(b2): q[i+k] += p*z
    return dict(x=x, c=(-q[0]/5).sqrt(), s=Q(1, 2), U2=q[2], U3=q[3], U4=q[4], U5=arb(0), U6=U6, q5=q[5], v=-q[1])
NOMS = ("x", "c", "s", "U2", "U3", "U4", "U5", "U6")
def coef(p, th, d):                                               # tous les coefficients de (4.3)
    x, c, s, U2, U3, U4, U5, U6 = th; lam = {1: arb(1), 2: s, 3: T3}; q = ORDRE[p].count("*"); pen = PENTA[p]; La = sum((lam[t]*NB[t] for t in pen), arb(0)); rho = (x-La/2)/(5+2*s+T3+q-La); D0, A0 = U4*Q(3, 5), U3*Q(1, 10); o = dict(d=d, c=c, rho=rho, q=q, lam=lam, eta=d*(3+D0*d*d).sqrt(), A0=A0, z=A0*d**4, w={}, B={}, pen=pen, tau=3*rho/(1+rho))
    o["g"] = ((3-o["tau"])*(1+o["tau"])).sqrt(); eb = {1: arb(0), 2: U5/s, 3: U6/T3}
    for t in (1, 2, 3):
        if t in pen: w, dd, a, cD, cA = Q(1, 2), Q(1, 2), Q(3, 2), arb(3), arb(5)
        else: w, dd, a, cD, cA = (1+rho)/3, rho, 1+rho, o["tau"]*(1+o["tau"]), arb(0)
        G = (a*a*a-dd*dd*dd)/6; C = lambda ch, r: w*ch/2*(3*G-Q(3, 2)*r*r)*(3*G-Q(3, 2)*r*r); J = Q(9, 40)*(a*a*a*a*a-dd*dd*dd*dd*dd)+C(cD, dd)-C(cA, a); l2 = lam[t]*lam[t]
        o["w"][t] = w; o["B"][t] = 1-3*G*l2*(d*d)+c*(d**3)+(-(U2+eb[t])/10-D0*G*l2-J*l2*l2)*d**4
    return o
def f01(o, X):                                                    # f et f'
    d = o["d"]; P = (o["c"]*d-X*X)*d; r = (X*X-P*P).sqrt(); return r+o["z"]*X*X, X*(1+2*d*P)/r+2*o["z"]*X
def e_tri(o, y): return ((1-o["tau"])*(y*y-3)+o["g"]*(3-y)*((3-y)*(1+y)).sqrt())/(4*o["tau"])
def de_tri(o, y): return y*((1-o["tau"])-o["g"]*((3-y)/(1+y)).sqrt())/(2*o["tau"])
def penta(a, b):                                                  # (1, e^ia, e^ib, e^-ib, e^-ia) : E, L et leurs derivees
    ca, sa, cb, sb = a.cos(), a.sin(), b.cos(), b.sin(); cm, sm, cp, sp = cb*ca+sb*sa, sb*ca-cb*sa, ca*cb-sa*sb, sa*cb+ca*sb; c2a, s2a, c2b, s2b = ca*ca-sa*sa, 2*sa*ca, cb*cb-sb*sb, 2*sb*cb
    return 2*ca+2*cm+c2b-2*cb-2*cp-c2a, 1+2*ca+2*cb, -2*sa+2*sm+2*sp+2*s2a, -2*sm-2*s2b+2*sb+2*sp, -2*sa, -2*sb
def groupes(p, prof): return [(t, e, n) for t, k in zip((1, 2, 3), prof) for e, n in (("A", k), ("D", NB[t]-k))]
def inconnues(p, prof):                                           # formes a resoudre pour ce profil (multiplicite non nulle)
    L = []
    for t, e, n in groupes(p, prof):
        if n and (t in PENTA[p] or e == "D"): L.append((t, e))
    return L
def depart(p, prof, o):
    v = [val(o["rho"])*0]; Y = arb(0)
    for t, e, n in groupes(p, prof): Y += n*val(o["lam"][t])*(val(o["w"][t])*(3 if e == "A" else val(o["tau"])) if t not in PENTA[p] else (Q(3, 2) if e == "A" else Q(1, 2)))
    v[0] = (Y+o["q"]*val(o["rho"])).mid()
    for t, e in inconnues(p, prof): v += [(arb.pi()/3).mid(), ((arb.pi() if e == "A" else 2*arb.pi())/3).mid()] if t in PENTA[p] else [val(o["tau"]).mid()]
    return v
def profil(p, o, prof, v):                                        # equations du profil, hauteur, donnees
    X = v[0]; fx, f1 = f01(o, X); et = o["eta"]; H2 = f1*f1+et*et*X*X; H = H2.sqrt(); rac = lambda R: (H2-et*et*R*R).sqrt(); eq = []; som = -(et*X/H).asin(); h = fx-X*f1/2; i = 1; R_ = {}; F = {}
    def ajoute(R, n):
        nonlocal som, h; som = som+(et*R/H).asin()*n; h = h+R*rac(R)*n/2
    for t, e, n in groupes(p, prof):
        if not n: continue
        lw = o["lam"][t]*o["w"][t]
        if t in PENTA[p]: a, b = v[i], v[i+1]; i += 2; E, L, Ea, Eb, La, Lb = penta(a, b); R = lw*L; r = rac(R); eq += [o["B"][t]*Ea+r*La, o["B"][t]*Eb+r*Lb]; F[t, e] = (a, b)
        elif e == "A": R = lw*3; E = Q(3, 2)*(1-o["tau"])/o["tau"]; F[t, e] = arb(3)
        else: y = v[i]; i += 1; R = lw*y; eq.append(o["B"][t]*de_tri(o, y)+rac(R)); E = e_tri(o, y); F[t, e] = y
        ajoute(R, n); h = h+lw*o["B"][t]*E*n; R_[t, e] = R
    if o["q"]: ajoute(o["rho"], 1)
    return [som/et]+eq, h, dict(X=X, H=H, R=R_, F=F)
def systeme(p, d):                                                # 8 parametres + tous les profils gagnants : F(v) = 0
    tailles = [1+sum(2 if t in PENTA[p] else 1 for t, e in inconnues(p, pr)) for pr in PROF]
    def F(v):
        o = coef(p, v[:8], d); i = 8; eq, hs = [], []
        for pr, n in zip(PROF, tailles): e, h, _ = profil(p, o, pr, v[i:i+n]); i += n; eq += e; hs.append(h)
        return eq+[(h-hs[0])/d**4 for h in hs[1:]]
    return F, tailles
