"""Enumerate the words independently of the Taylor-series implementations."""
from itertools import product
from math import prod

# All labelled triangles/pentagons use 1 for A and 0 for D.
# Every D on a triangle has three realizations, every pentagon has ten.
def profile(word,types):
    return tuple(sum(bit for key,bit in zip(types,word) if key==c) for c in sorted(set(types)))

def check(r,types,allowed,expected,extra=0,pentagon=None):
    rows=[]
    for word in product((0,1),repeat=len(types)):
        pi=profile(word,types)
        if pi not in allowed:continue
        ways=prod(10 if k==pentagon else (1 if bit else 3) for k,bit in zip(types,word))
        if r==23 and sum(word)<=2:ways*=2
        rows.append((pi,ways))
    assert r==extra+sum(5 if k==pentagon else 3 for k in types)
    assert set(allowed)=={pi for pi,n in rows}
    totals=len(rows),sum(n for pi,n in rows)
    assert totals==expected,(r,totals,expected)
    if r==25:
        assert [sum(n for pi,n in rows if pi==p) for p in allowed]==[540,1620,1620,4860,270,2430,810,405,1]
    d=r*r-r-1
    assert d>(r-1)**2 and d<=totals[1]
    print(r,*totals,d,r+1)

if __name__=="__main__":
    if not __debug__:raise RuntimeError('Enable assertions.')
    print('Choi_rank words contacts target_length size')
    check(22,'1112111',[(2,0),(3,0),(2,1),(4,0),(3,1),(4,1),(6,1)],(101,7561),1)
    check(23,'1112111',list(product(range(1,5),range(2))),(112,22869),2)
    check(24,'22212222',[(0,4),(0,5),(1,2),(1,3),(1,7)],(113,11341))
    nine=[(3,1,1),(3,1,0),(2,1,1),(2,1,0),(3,2,0),(3,0,0),(2,2,0),(4,0,0),(5,2,1)]
    for p,n in enumerate([12556,12556,56260,56260,427600],25):
        pentagon={27:'3',28:'3',29:'2'}.get(p)
        check(p,'12131121',nine,(116,n),1+int(p in (26,28)),pentagon)
    assert (25**2-(8*25+6)//5,25**2-8*25//5+1,25**2-25-1)==(584,586,599)
