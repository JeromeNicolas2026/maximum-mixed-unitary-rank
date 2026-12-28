"""Five-phase branches in F_p[d]/(d^degree), d=H-1.

The returned tuple (L,E,z,w) uses E=C_1-C_2 for the internal energy.
The total height is E+(1+d)L. Before specializing i and sqrt(3), w is
the formal conjugate of z and hence its coordinatewise inverse.
"""
from flint import nmod_poly

def orbit(p, i, r, degree, type):
    """type=0 for D, type=1 for A. degree includes the constant term."""
    p,i,r,degree=map(int,(p,i,r,degree))
    if type not in (0,1) or degree<1 or p%12!=1 or (i*i+1)%p or (r*r-3)%p:
        raise ValueError('Check p, i, r, degree and type.')
    def P(a): return nmod_poly(a,p)
    one=P([1])
    H=P([1,1])
    # Reflection j -> -j followed by conjugation fixes the two branches
    # by local uniqueness. In particular z_0=1 and L is real.
    u0=(1+i*r)*pow(2,-1,p)%p
    v0=u0 if type else u0*u0%p
    def states(u,v,n):
        U=u.inverse_series_trunc(n)
        V=v.inverse_series_trunc(n)
        return [one,u,v,V,U],[one,U,V,v,u]
    def field(z,j,h):
        return h+z[j-1]+z[(j+1)%5]-z[j-2]-z[(j+2)%5]
    def F(u,v,n,h):
        z,w=states(u,v,n)
        return tuple((w[j]*field(z,j,h)-z[j]*field(w,j,h)).truncate(n) for j in (1,2))
    # The two components of F are 2i times the angular derivatives.
    # Two evaluations on dual numbers give the Jacobian in u,v.
    a,c=(int(f[1]) for f in F(P([u0,1]),P([v0]),2,one))
    b,d=(int(f[1]) for f in F(P([u0]),P([v0,1]),2,one))
    inv=pow((a*d-b*c)%p,-1,p)
    u,v=P([u0]),P([v0])
    # At order k the change in the residual is the constant Jacobian
    # times the two unknown coefficients. Set the residual to zero.
    for k in range(1,degree):
        f,g=(int(h[k]) for h in F(u,v,k+1,H))
        u[k]=((b*g-d*f)*inv)%p
        v[k]=((c*f-a*g)*inv)%p
    z,w=states(u,v,degree)
    L=sum(z)
    # Symmetrize the two directions to recover the real part of the product.
    E=(pow(2,-1,p)*sum(w[j]*field(z,j,0) for j in range(5))).truncate(degree)
    assert L==sum(w) and int(L[0])==1+2*type and int(E[0])==5-2*type
    assert all((x*y).truncate(degree)==one for x,y in zip(z,w))
    assert all((w[j]*field(z,j,H)-z[j]*field(w,j,H)).truncate(degree).is_zero() for j in range(5))
    assert (E.derivative()+H*L.derivative()).truncate(degree-1).is_zero()
    return L,E,z,w

