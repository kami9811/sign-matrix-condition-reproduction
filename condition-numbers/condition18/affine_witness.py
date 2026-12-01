"""Sign matrix of order 18 attaining spectral condition number sqrt(2)."""
from itertools import product

def build():
    points=list(product(range(3),repeat=2))
    support={(0,0),(1,0),(2,1)}
    other={(y,x) for x,y in support}
    def translate(subset):
        return [[1-2*int(((v[0]-u[0])%3,(v[1]-u[1])%3) in subset)
                 for v in points] for u in points]
    p,q=translate(support),translate(other)
    return [a+b for a,b in zip(p,q)]+[
        [-x for x in a]+list(b) for a,b in zip(zip(*q),zip(*p))]

def verify():
    x=build()
    raw=[[sum(a*b for a,b in zip(u,v)) for v in x] for u in x]
    points=list(product(range(3),repeat=2))
    s=[[0 if u==v else (-1 if u[0]==v[0] or u[1]==v[1] else 1)
        for v in points] for u in points]
    assert all(sum(row)==0 for row in s)
    assert [[sum(a*b for a,b in zip(i,j)) for j in s] for i in s]==[
        [9*(i==j)-1 for j in range(9)] for i in range(9)]
    for i,j in product(range(18),repeat=2):
        assert raw[i][j]==18*(i==j)+2*(i//9==j//9)*s[i%9][j%9]
    print('Gram eigenvalues 12 (multiplicity 8), 18 (2), 24 (8); squared condition number 2.')
    print('determinant magnitude',12**4*18*24**4)

if __name__=='__main__':verify()
