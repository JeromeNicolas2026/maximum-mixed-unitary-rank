"""Contrôle du terme de rang neuf par le système angulaire initial complet."""
from lift import *
def verify(z,P,mu):
    dz,dp,dm,R=tangent(z,P,mu)
    B=[arb(0)]*9; B1=[arb(0)]*9; Rd=arb_mat(9,9)
    for i,j in pair9:
        x=z[i].conjugate()*z[j]
        dx=dz[i].conjugate()*z[j]+z[i].conjugate()*dz[j]
        h,k=hc[i,j]
        w=( (k-2*dm*pcoef[i]*pcoef[j]+mu*(a[i]*pcoef[j]+pcoef[i]*a[j]))*x+(h-2*mu*pcoef[i]*pcoef[j])*dx ).real
        Rd[i,i]-=w
        if j<8:
            Rd[j,j]-=w
            Rd[i,j]+=w
            Rd[j,i]+=w
        if (i,j) in ((5,7),(6,8)):
            f=1 if i==5 else -1
            B[i]+=f*x.imag
            B1[i]+=f*dx.imag
            if j<8:
                B[j]-=f*x.imag
                B1[j]-=f*dx.imag
    for j in range(8):
        Rd[j,8]=Rd[8,j]=(-2*pcoef[j]*(dp.conjugate()*z[j]+P.conjugate()*dz[j])+a[j]*P.conjugate()*z[j]).imag
    k=arb_mat([B]).transpose()
    dk=arb_mat([B1]).transpose()
    U=-R.solve(k)
    return (U.transpose()*k)[0,0],(U.transpose()*(dk*2+Rd*U))[0,0]
def test():
    z=[]
    for i,r in enumerate(rowsinv):
        v,v1=verify(*r[4:])
        z.extend([v-B0[i,34],v1-B1[i,34]])
    print('Contrôle direct des 33 réponses et de leurs dérivées, écart maximal',max(abs(x).upper() for x in z).str(4))
    assert len(z)==66 and all(x.contains(0) and abs(x)<arb('1e-150') for x in z)
if __name__=='__main__':test()
