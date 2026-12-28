"""Deux tests de rang en précision 2600 bits. Les bornes supérieures sur les rangs initiaux sont prouvées dans le texte."""
from lift import *
from pivots import *
def verify(M,N,R,C,I,J,rank):
    assert len(R)==len(C)==30 and len(I)==len(J)==rank
    T=mat(M,R,C)
    d0=T.det()
    assert abs(d0)>0
    K=projector(M,R,C)
    A=hcat(mat(M,range(M.nrows()),C),N*K)
    d1=mat(A,I,J).det()
    assert abs(d1)>0
    print("Ordre 30",d0.str(9),"puis ordre",rank,d1.str(9))
    return A
assert A0.ncols()==38 and A0.nrows()==45 and B0.ncols()==35 and B0.nrows()==33
assert len(I)==33 and len(DD)==15
assert set(I).union([32])==set(range(40))-set([9,11,15,18,20,37])
assert 34 not in J3
print("Différences dans les orbites")
L0=verify(A0,A1,I0,J0,I2,J2,38)
print("Fonctions constantes sur les orbites et réponse à la seconde déformation")
L1=verify(B0,B1,I3,J3,I4,J4,33)
print("Rang final 38 + 33 = 71")
