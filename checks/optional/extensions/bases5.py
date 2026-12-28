"""Starting ranks 22 to 26 at explicit parameters. Data are enclosed in real and complex balls.
B.profils and B.J give the lists and distinguished profiles.
B.contact(profile, word, shifts) gives the vector normalized by the old linear form.
B.vL and B.vF list the coefficients of the linear forms. B.M is the Hermitian matrix of the energy.
B.v and B.mu contain the profile values. B.hs gives the common height."""
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mu_lib import *
import explicite as EX
from itertools import combinations, product

zc = lambda x: x.conjugate()
ex = lambda a: acb(a.cos(), a.sin())
n2 = lambda z: z.real * z.real + z.imag * z.imag
I_ = acb(0, 1)


class Commun:
    def _poser(s):
        s.v, s.mu = {}, {}
        for pr in s.profils:
            m = next(m for a, m in s.mots if a == pr)
            b = s.contact(pr, m, [0] * s.nsym)
            s.v[pr] = s.lin(s.vF, b)
            s.mu[pr] = s._mu(pr, b)

    def lin(s, w, b):
        return sum((x * y for x, y in zip(w, b)), acb(0))

    def valeur(s, b):
        y = s.M * acb_mat([[z] for z in b])
        return sum((zc(b[a]) * y[a, 0] for a in range(s.p)), acb(0)).real

    def gradients(s, b):  # derivees angulaires de H et de Gamma = (|L|^2 - 1)/2
        y = s.M * acb_mat([[z] for z in b])
        l = s.lin(s.vL, b)
        gH = [2 * (zc(b[a]) * y[a, 0]).imag for a in range(s.p)]
        gG = [(zc(l) * I_ * s.vL[a] * b[a]).real for a in range(s.p)]
        return gH, gG

    def matrice_vide(s):
        return acb_mat(s.p, s.p)

    def _tri(s, M, I, cr, ci):  # + cr Re R + ci Im R, R = somme conj(z_j) z_{j+1}
        for k in range(3):
            a, b = I[k], I[(k + 1) % 3]
            M[a, b] += acb(cr, -ci) / 2
            M[b, a] += acb(cr, ci) / 2

    def _im(s, M, a, b, c):  # + c Im(conj(x_a) x_b)
        M[a, b] += acb(0, -c) / 2
        M[b, a] += acb(0, c) / 2


class Chaine5(Commun):
    """rangs 22, 25, 26 : une phase de reference, delta = 1/dn"""

    def __init__(s, p, dn, rayon="1e-220"):
        s.p, s.dn = p, dn
        C = s.C = EX.Chaine(p, Q(1, dn))
        s.certifie, _ = C.parametres(arb(rayon))
        o, d = C.o, C.d
        s.nom = f"r = {p}, delta = 1/{dn}"
        s.profils = list(C.gag)
        s.J = [(2, 0), (3, 0), (4, 0)] if p == 22 else [C.gag[0], C.gag[1], C.gag[3]]
        s.mots = C.mots()
        s.nsym = len(C.mot)
        s.w = C.poids()
        ds, Ds2 = 1 / (2 * d), 1 / (4 * d * d) + d * o["c"]
        s.ds, s.Ds2 = ds, Ds2
        Ds = Ds2.sqrt()
        s.vL = [acb(ds / Ds)] + [acb(x / Ds) for x in s.w[1:]]
        s.vS = [acb(0)] + [acb(x) for x in s.w[1:]]
        s.vF = s.vS if p == 22 else [acb(1)] + [acb(0)] * (p - 1)
        s.nomF = "S" if p == 22 else "beta_0"
        M = s.matrice_vide()
        grp, k = [-1], 1
        for i, c in enumerate(C.mot):
            n = 1 if c == "*" else 3
            grp += [i] * n
            if c != "*":
                t = int(c)
                ta, g = o["taut"][t], o["gt"][t]
                f = o["lam"][t] * o["w"][t] * o["B"][t] / (2 * ta)
                s._tri(M, list(range(k, k + 3)), f * (1 - ta), f * g)
            k += n
        s.grp = grp
        for b in range(1, p):
            s._im(M, 0, b, s.w[b])
            for a in range(1, p):
                M[a, b] += acb(o["z"] * s.w[a] * s.w[b])
                if grp[a] < grp[b]:
                    s._im(M, a, b, o["eta"] * s.w[a] * s.w[b])
        s.M = M
        s.hs = C.C[C.gag[0]][1]
        s._poser()

    def _mu(s, pr, b):
        S = s.lin(s.vS, b) / b[0]
        return -s.Ds2 * S.real / (s.ds * S.imag)

    def symetries(s, m):
        return [s.C.sym(c, l) for c, l in zip(s.C.mot, m)]

    def contact(s, pr, m, dec):
        b, _ = s.C.contact(pr, m, dec)
        l = s.lin(s.vL, b)
        return [z / l for z in b]

    def donnees(s, pr):
        return s.C.C[pr][2]


class Base23(Commun):
    """rang 23 : sept triangles, deux references, t = 1/tn"""

    TY = [1, 1, 1, 2, 1, 1, 1]
    NB = {1: 6, 2: 1}

    def __init__(s, tn, rayon="1e-220"):
        s.p, s.tn, s.nom = 23, tn, f"r = 23, t = 1/{tn}"
        RHO = {1: Q(1, 8), 2: Q(1, 4)}
        s.W = {i: (1 + RHO[i]) / 3 for i in (1, 2)}
        s.TAU = {i: RHO[i] / s.W[i] for i in (1, 2)}
        s.G0 = {i: ((3 - s.TAU[i]) * (1 + s.TAU[i])).sqrt() for i in (1, 2)}
        GG = {i: ((1 + RHO[i]) ** 3 - RHO[i] ** 3) / 6 for i in (1, 2)}
        s.GG = GG
        GAG = s.profils = [(k, l) for k in range(1, 5) for l in (0, 1)]
        s.J = [(1, 0), (2, 0), (3, 0)]
        r2, r3 = arb(2).sqrt(), arb(3).sqrt()
        r6 = r2 * r3
        p2, p1, p0 = 14 * r3 / 3 - 5 * r2, 40 * r2 - 34 * r3, 184 * r3 / 3 - 75 * r2
        a0 = 1 / p2
        al = a0 * a0 / 2
        cc = (49 - 20 * r6) / 3
        U0 = 68 * al / 3 - 2 * a0 * (p2 - p1 + p0) - 2 * (1 - a0 * p1 / 2) ** 2
        hj = {1: al * 4 / 3 - U0, 2: -al / 3 - U0, 3: al * cc - U0}

        def Kq(i):
            r = RHO[i]
            m = r * (1 + s.TAU[i]) / 2
            b = U0 + a0 * a0 / 2 * (1 + 3 * r)
            return -9 * a0**4 / 40 * ((1 + r) ** 5 - r**5) - m * b * b, 3 * a0 * a0 * GG[i] - 2 * m * b, -m

        k1, k2 = Kq(1), Kq(2)
        le = k2[2] - k1[2]
        ze = -le * (hj[2] + hj[3]) - (k2[1] - k1[1])
        v0 = ze * U0 + k2[0] - k1[0] - le * hj[2] * hj[3]
        TH0 = s.TH0 = [a0, -25 * al / 3, 68 * al / 3, 1 - a0 * p1 / 2, a0 * (p2 - p1 + p0), ze, v0]
        s.hj, s.al, s.cc = hj, al, cc
        ta = [len(s._dep(pr)) for pr in GAG]
        v = None
        for k in [k for k in (1000, 700, 500, 400, 330, 280, 240, 210, 185, 165, 150, 138, 127, 117, 108, 100, 93, 87, 81, 76, 72, 68, 64, 61, 58, 55, 52) if k > tn] + [tn] if tn < 1000 else [tn]:
            s._fixe(Q(1, k))
            if v is None:
                o = s._coef(TH0)
                v = [x.mid() for x in TH0]
                for pr in GAG:
                    v += newton(lambda y: s._profil(o, pr, y)[0], s._dep(pr))
            w_ = newton(lambda z: s._syst(z, ta), v)
            assert v is None or k >= 1000 or abs(fl(w_[0]) - fl(v[0])) < 0.002, "saut de branche"
            v = w_
        s.certifie, V = krawczyk(lambda z: s._syst(z, ta), v, arb(rayon))
        s.th = V[:7]
        o = s.o = s._coef(s.th)
        s.CC, i = {}, 7
        for pr, n in zip(GAG, ta):
            s.CC[pr] = s._profil(o, pr, V[i : i + n])
            i += n
        s.hs = s.CC[1, 0][1]
        lw = s.lw = {i: o["lam"][i] * s.W[i] for i in (1, 2)}
        t, u = s.t, s.u
        ds = 1 / (2 * t)
        s.ds, s.Ds2 = ds, ds * ds + o["C"]
        Ds = s.Ds2.sqrt()
        wt = [lw[i] for i in s.TY for _ in range(3)]
        s.w = wt
        s.vS = [acb(x) for x in wt] + [acb(0)] * 2
        s.vR = [acb(0)] * 21 + [acb(Q(1, 2))] * 2
        s.vL = [acb(x / Ds) for x in wt] + [acb(ds / (2 * Ds))] * 2
        s.vF, s.nomF = s.vS, "S"
        M = s.matrice_vide()
        for k, i in enumerate(s.TY):
            f = lw[i] * o["b"][i] / (2 * s.TAU[i])
            s._tri(M, [3 * k, 3 * k + 1, 3 * k + 2], f * (1 - s.TAU[i]), f * s.G0[i])
        for b in range(21):
            for r in (21, 22):
                s._im(M, r, b, wt[b] / 2)
            for a in range(21):
                M[a, b] += acb(u * (o["B"] + 2 * o["T"]) * wt[a] * wt[b])
                if a // 3 < b // 3:
                    s._im(M, a, b, o["eta"] * wt[a] * wt[b])
        for r in (21, 22):
            for q in (21, 22):
                M[r, q] += acb(-o["T"] / 8)
        for a in range(23):
            M[a, a] += acb(o["T"] / 2 / 23)
        s.M = M
        s.mots = [(pr, "".join("A" if (i in A if s.TY[i] == 1 else pr[1]) else "D" for i in range(7))) for pr in GAG for A in combinations([i for i in range(7) if s.TY[i] == 1], pr[0])]
        s.nsym = 8
        s._prof = {m: pr for pr, m in s.mots}
        s._poser()

    def _fixe(s, t):
        s.t, s.u = t, t * t

    def _coef(s, th):
        u, t = s.u, s.t
        a, B, E, T, Cc, z, v = th
        o = dict(T=T, C=Cc, B=B, a=a, eta=a * arb(3).sqrt() * t, lam={1: arb(1), 2: 1 + u * z})
        U = o["U"] = E - 2 * Cc - 2 * T * T
        e2 = 3 * a * a * u
        o["b"] = {i: 1 - e2 * o["lam"][i] * o["lam"][i] * s.GG[i] - u * U + (u * u * v if i == 2 else 0) for i in (1, 2)}
        o["m"] = ((1 + 4 * u * Cc) * (1 + 4 * u * T * T)).sqrt()
        o["J"] = ((1 + 4 * u * Cc) / (1 + 4 * u * T * T)).sqrt()
        return o

    def _ext(s, o, X, sep):
        u = s.u
        if sep:
            return X * o["m"] + u * o["B"] * X * X - 2 * u * o["T"] * o["C"], o["m"] + 2 * u * o["B"] * X
        q = o["C"] - X * X
        r = (X * X - u * q * q).sqrt()
        return r + u * (o["B"] + 2 * o["T"]) * X * X, X * (1 + 2 * u * q) / r + 2 * u * (o["B"] + 2 * o["T"]) * X

    def qe(s, o, X):
        return o["C"] + X * X - 2 * o["T"] * X * o["J"]

    def _grp(s, pr):
        return [(i, e, n) for i, k in zip((1, 2), pr) for e, n in (("A", k), ("D", s.NB[i] - k)) if n]

    def _dep(s, pr):
        return [arb(1 + sum(pr))] + [s.TAU[i].mid() for i, e, n in s._grp(pr) if e == "D"]

    def _profil(s, o, pr, v):
        T, G = s.TAU, s.G0
        X = v[0]
        fx, f1 = s._ext(o, X, sum(pr) in (1, 2))
        et = o["eta"]
        H2 = f1 * f1 + et * et * X * X
        H = H2.sqrt()
        rac = lambda R: (H2 - et * et * R * R).sqrt()
        eq, som, h, k, R_, F = [], -(et * X / H).asin(), fx - X * f1 / 2, 1, {}, {}
        for i, e, n in s._grp(pr):
            lw = o["lam"][i] * s.W[i]
            if e == "A":
                R, E, F[i, e] = lw * 3, Q(3, 2) * (1 - T[i]) / T[i], arb(3)
            else:
                y = v[k]
                k += 1
                R = lw * y
                eq.append(o["b"][i] * y * ((1 - T[i]) - G[i] * ((3 - y) / (1 + y)).sqrt()) / (2 * T[i]) + rac(R))
                E, F[i, e] = ((1 - T[i]) * (y * y - 3) + G[i] * (3 - y) * ((3 - y) * (1 + y)).sqrt()) / (4 * T[i]), y
            som = som + (et * R / H).asin() * n
            h = h + R * rac(R) * n / 2 + lw * o["b"][i] * E * n
            R_[i, e] = R
        return [som / et] + eq, h, dict(X=X, H=H, R=R_, F=F)

    def _syst(s, v, ta):
        o = s._coef(v[:7])
        i, eq, h = 7, [], {}
        for pr, n in zip(s.profils, ta):
            e, h[pr], _ = s._profil(o, pr, v[i : i + n])
            i += n
            eq += e
        u = s.u
        return eq + [(h[a] - h[1, 0]) / u for a in ((2, 0), (3, 0), (4, 0), (4, 1))] + [(h[j - 1, 1] - h[j, 0]) / (u * u) for j in (2, 3, 4)]

    def _mu(s, pr, b):
        R, S = s.lin(s.vR, b), s.lin(s.vS, b)
        z = S / R  # R > 0 apres rotation : S/R a l'argument de S
        return -s.Ds2 * z.real / (s.ds * z.imag)

    def symetries(s, m):
        return [list(range(3)) if l == "D" else [0] for l in m] + [[0, 1] if sum(s._prof[m]) <= 2 else [0]]

    def brut(s, pr, m, dec):  # normalisation W = r0 > 0
        d, o, t, u = s.CC[pr][2], s.o, s.t, s.u
        X, H, et = d["X"], d["H"], o["eta"]
        sep = sum(pr) in (1, 2)
        q_ = s.qe(o, X) if sep else arb(0)
        r0 = (1 + 4 * u * q_).sqrt()
        re = t * (o["C"] - X * X - q_) / r0
        S = acb(re, (X * X - re * re).sqrt())
        ph, b = -(et * X / H).asin(), []
        for i, l, k in zip(s.TY, m, dec):
            R = d["R"][i, l]
            a = (et * R / H).asin()
            r = S / X * ex(ph + a)
            ph = ph + 2 * a
            co = (d["F"][i, l] - 1) / 2
            v = acb(1) if l == "A" else acb(co, (1 - co * co).sqrt())
            f = [acb(1), v, zc(v)]
            b += [r * f[(j - k) % 3] for j in range(3)]
        y = 2 * t * (-q_).sqrt() if sep else arb(0)
        w = [acb(r0, y), acb(r0, -y)]
        return b + (w if dec[7] == 0 else w[::-1])

    def contact(s, pr, m, dec):
        b = s.brut(pr, m, dec)
        l = s.lin(s.vL, b)
        return [z / l for z in b]

    def donnees(s, pr):
        return s.CC[pr][2]


class Base24(Commun):
    """rang 24 : huit triangles, S = 1, h = t^2, t = 1/tn. Profils raffines (k, l, premiere lettre) du §8.2."""

    TY = [2, 2, 2, 1, 2, 2, 2, 2]
    NB = {1: 1, 2: 7}

    def __init__(s, tn, rayon="1e-220"):
        s.p, s.tn, s.nom = 24, tn, f"r = 24, t = 1/{tn}"
        s.t = Q(1, tn)
        s.h = s.t * s.t
        s.a00, s.b00 = (arb.pi() / 16).sin(), (arb.pi() / 16).cos()
        s.al = s.a00 / (3 * s.b00)
        s.ka = s.al**3 / 6
        s.pi2 = arb.pi() / 2
        s.gros = [(0, 4), (0, 5), (1, 2), (1, 3), (1, 7)]
        TH0 = s.TH0 = [1 / arb(2).sqrt(), arb(-3), Q(-7, 4), Q(-7, 8)]
        o = s._coef(TH0)
        ta = [len(s._dep(pr)) for pr in s.gros]
        v = [x.mid() for x in TH0]
        for pr in s.gros:
            v += newton(lambda y: s._profil(o, pr, y)[0], s._dep(pr))
        F = lambda z: s._syst(z, ta)
        v = newton(F, v)
        s.certifie, V = krawczyk(F, v, arb(rayon))
        s.th = V[:4]
        o = s.o = s._coef(s.th)
        s.CC, i = {}, 4
        for pr, n in zip(s.gros, ta):
            s.CC[pr] = s._profil(o, pr, V[i : i + n])
            i += n
        s.hs = s.CC[0, 4][1]
        a, A, B, t = o["a"], o["A"], o["B"], s.t
        s.w = [a / 3] * 24
        s.vS = s.vL = [acb(a / 3)] * 24
        s.vF, s.nomF = [acb(a / 3)] * 3 + [acb(0)] * 21, "L_1"
        M = s.matrice_vide()
        for k, i in enumerate(s.TY):
            s._tri(M, [3 * k, 3 * k + 1, 3 * k + 2], A[i], t * B[i])
        for x in range(24):
            for y in range(24):
                if x // 3 < y // 3:
                    s._im(M, x, y, a * a / 9)
        s.M = M
        gm = [(pr, "".join("A" if (i in S_ if s.TY[i] == 2 else pr[0]) else "D" for i in range(8))) for pr in s.gros for S_ in combinations([i for i in range(8) if s.TY[i] == 2], pr[1])]
        s.mots = [((*pr, m[0]), m) for pr, m in gm]
        s.profils = sorted({a for a, _ in s.mots})
        s.J = [(0, 4, "D"), (0, 5, "D"), (1, 3, "A")]
        s.nsym = 8
        s._poser()

    def _coef(s, th):
        chi, e, U, V = th
        h = s.h
        q = chi * chi
        d = s.al * (e + 1 + 7 * q)
        a = s.a00 + h * s.b00 / 8 * d
        b = (1 - a * a).sqrt()
        K = a / (18 * b)
        G = a * a * a / (162 * b * b * b) - K / 12
        o = dict(a=a, b=b, d=d, K=K, A={}, B={}, w={1: arb(1), 2: chi})
        for i, w, P in ((1, arb(1), U), (2, chi, V)):
            Zs = w * w
            o["A"][i] = -(a * b) / 9 + h / 3 * K * Zs + h * h / 3 * (G * Zs * Zs * Zs + s.ka * P) / Zs
            o["B"][i] = 2 * K * w
        return o

    def _grp(s, pr):
        return [(i, e, n) for i, k in zip((1, 2), pr) for e, n in (("A", k), ("D", s.NB[i] - k)) if n]

    def _dep(s, pr):
        return [(-s.al * (val(s.TH0[1]) + pr[0] + Q(pr[1], 2))).mid()] + [(arb(1) if i == 1 else s.TH0[0]).mid() for i, e, n in s._grp(pr) if e == "D"]

    def _profil(s, o, pr, v):
        h = s.h
        u = v[0] * h
        H2 = 1 + u * u
        H = H2.sqrt()
        eq, som, val_, k, R_, F = [], u.atan() - s.pi2, -u / 2, 1, {}, {}
        for i, e, n in s._grp(pr):
            if e == "A":
                r = o["a"]
                Qj = (H2 - r * r).sqrt()
                loc, F[i, e] = o["A"][i] * 3, arb(0)
            else:
                z = v[k]
                k += 1
                Z = z * z
                sg = (1 - Z * h / 4).sqrt()
                r = o["a"] * (1 - Z * h / 3)
                Qj = (H2 - r * r).sqrt()
                eq.append((o["A"][i] * (Z * h - 3) - o["a"] * Qj / 3) / h + o["B"][i] * (z * sg * Q(3, 2) - z * Z * h / 8 / sg))
                loc = o["A"][i] * (3 - Z * h * 3 + Z * Z * h * h / 2) + o["B"][i] * z * Z * sg * h * h
                F[i, e] = Z * h
            som = som + (r / H).asin() * n
            val_ = val_ + (r * Qj / 2 + loc) * n
            R_[i, e] = r
        return [som / h] + eq, val_, dict(u=u, H=H, R=R_, p=F)

    def _syst(s, v, ta):
        o = s._coef(v[:4])
        i, eq, H = 4, [], []
        for pr, n in zip(s.gros, ta):
            e, x, _ = s._profil(o, pr, v[i : i + n])
            i += n
            eq += e
            H.append(x)
        return eq + [(x - H[0]) / (s.h * s.h * s.h) for x in H[1:]]

    def _mu(s, pr, b):
        return -s.CC[pr[:2]][2]["u"]

    def symetries(s, m):
        return [list(range(3)) if l == "D" else [0] for l in m]

    def contact(s, pr, m, dec):
        d = s.CC[pr[:2]][2]
        u, H = d["u"], d["H"]
        ph, b = -(s.pi2 - u.atan()), []
        for i, l, k in zip(s.TY, m, dec):
            g = (d["R"][i, l] / H).asin()
            e = ex(ph + g)
            ph = ph + 2 * g
            co = 1 - d["p"][i, l] / 2
            v = acb(1) if l == "A" else acb(co, (1 - co * co).sqrt())
            f = [acb(1), v, zc(v)]
            b += [e * f[(j - k) % 3] for j in range(3)]
        return b

    def donnees(s, pr):
        return s.CC[pr[:2]][2]


def base(p, n):
    return Base23(n) if p == 23 else Base24(n) if p == 24 else Chaine5(p, n)


DEFAUT = {22: 50, 23: 100, 24: 30, 25: 50, 26: 50}
