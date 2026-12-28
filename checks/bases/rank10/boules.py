"""Arb balls, automatic differentiation, Newton iteration and Krawczyk inclusion."""
import flint
from flint import arb, acb, arb_mat, acb_mat, fmpq

def Q(a, b=1):
    return arb(fmpq(a, b))

class D:
    __slots__ = ('v', 'g')

    def __init__(s, v, g=None):
        s.v, s.g = (v, g if g is not None else {})

    def __add__(a, b):
        if not isinstance(b, D):
            return D(a.v + b, a.g)
        g = dict(a.g)
        for k, x in b.g.items():
            g[k] = g[k] + x if k in g else x
        return D(a.v + b.v, g)
    __radd__ = __add__

    def __neg__(a):
        return D(-a.v, {k: -x for k, x in a.g.items()})

    def __sub__(a, b):
        return a + -b

    def __rsub__(a, b):
        return -a + b

    def __mul__(a, b):
        if not isinstance(b, D):
            return D(a.v * b, {k: x * b for k, x in a.g.items()})
        g = {k: x * b.v for k, x in a.g.items()}
        for k, x in b.g.items():
            g[k] = g[k] + x * a.v if k in g else x * a.v
        return D(a.v * b.v, g)
    __rmul__ = __mul__

    def _f(a, v, d):
        return D(v, {k: x * d for k, x in a.g.items()})

    def inv(a):
        i = 1 / a.v
        return a._f(i, -i * i)

    def __truediv__(a, b):
        return a * (b.inv() if isinstance(b, D) else 1 / arb(b))

    def __rtruediv__(a, b):
        return a.inv() * b

    def sqrt(a):
        r = a.v.sqrt()
        return a._f(r, 1 / (2 * r))

    def asin(a):
        return a._f(a.v.asin(), 1 / (1 - a.v * a.v).sqrt())

def val(a):
    return a.v if isinstance(a, D) else a
fl = lambda a: float(val(a).mid())

def _duaux(v):
    return [D(x, {i: arb(1)}) for i, x in enumerate(v)]

def _jac(f, n):
    M = arb_mat(len(f), n)
    [M.__setitem__((i, k), x) for i, z in enumerate(f) for k, x in (z.g.items() if isinstance(z, D) else ())]
    return M

def newton(F, x0, tours=60, tol=None, amorti=False, bavard=False):
    x = [arb(a).mid() for a in x0]
    n = len(x)
    tol = tol or arb(2) ** (-(flint.ctx.prec * 3) // 4)
    for it in range(tours):
        f = F(_duaux(x))
        J = _jac(f, n)
        J = arb_mat(n, n, [J[i, k].mid() for i in range(n) for k in range(n)])
        dx = J.solve(arb_mat(n, 1, [-val(z).mid() for z in f]))
        m = max((abs(fl(dx[i, 0])) for i in range(n)))
        q = min(1.0, 0.3 / m) if amorti and m > 0 else 1.0
        x = [(x[i] + dx[i, 0] * q).mid() for i in range(n)]
        if bavard:
            print(it, m, max((abs(fl(z)) for z in f)), flush=True)
        if all(abs(dx[i,0])<tol for i in range(n)):
            return x
    raise ArithmeticError(f'Newton ne converge pas, dernier pas {m}')

def krawczyk(F, x, r):
    n = len(x)
    x = [a.mid() for a in x]
    un = arb_mat(n, n, [int(i == k) for i in range(n) for k in range(n)])
    J0 = _jac(F(_duaux(x)), n)
    Y = arb_mat(n, n, [J0[i, k].mid() for i in range(n) for k in range(n)]).inv()
    Y = arb_mat(n, n, [Y[i, k].mid() for i in range(n) for k in range(n)])
    f0 = arb_mat(n, 1, [val(z) for z in F([D(a) for a in x])])
    X = [a + arb(0, r) for a in x]
    J = _jac(F(_duaux(X)), n)
    K = Y * f0
    T = un - Y * J
    assert all(sum(abs(T[i,k]) for k in range(n)) < 1 for i in range(n))
    E = T * arb_mat(n, 1, [arb(0, r)] * n)
    return (all((abs(-K[i, 0] + E[i, 0]) < r for i in range(n))), X)
