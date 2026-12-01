"""Exact completion of the order-18 Rayleigh-witness census."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
import sys

from analyse import char, matrix

R = F(17, 8)


def reduction():
    vertex = 9 * (R+1) / (2*R)
    maximum = F(81) * (R-1)**2 / (4*R)
    assert 12 <= maximum < 13
    slack = maximum-12
    left,right=F(32,5),F(34,5)
    def f(x):
        return (9-x)*(R*x-9)
    assert left < vertex < right
    assert f(left)<12 and f(right)<12
    theta_left=(R+1)*left-18
    theta_right=(R+1)*right-18
    assert theta_left==2 and theta_right==F(13,4)
    assert 2*theta_left>slack


def integer_spectrum(g):
    polynomial=char(g)
    eigenvalues=[]
    for root in range(1,31):
        while len(polynomial)>1:
            quotient=[]
            a=0
            for c in polynomial[:-1]:
                a=root*a+c
                quotient.append(a)
            if root*a+polynomial[-1]:
                break
            polynomial=quotient
            eigenvalues.append(root)
    assert polynomial==[1]
    assert len(eigenvalues)==len(g)
    return tuple(eigenvalues)


def verify_counts(directory):
    assert not (directory/"11.g6").read_text().strip()
    core={}
    for n in (8,9,10):
        core[n]=Counter(integer_spectrum(matrix(raw))
                        for raw in (directory/f"{n}.g6").read_text().splitlines())
        print("core",n,dict(core[n]))
    assert core[8] == {(8,)*7+(16,):1,(6,)*3+(8,10)+(12,)*3:2}
    assert core[9] == {(8,)*8+(17,):1,(6,)*4+(9,)+(12,)*4:1}
    assert core[10] == {(6,)*5+(12,)*5:1}
    compatible=[]
    for n in (9,10):
        pairs=(product(core[n],core[18-n]) if n==10
               else combinations_with_replacement(sorted(core[n]),2))
        for a,b in pairs:
            eigenvalues=a+b
            ratio=F(max(eigenvalues),min(eigenvalues))
            determinant=prod(eigenvalues)
            square=isqrt(determinant)**2==determinant
            print("split",n,18-n,"squared condition",str(ratio),"square determinant",square)
            if square and ratio<=R:
                compatible.append(ratio)
    assert sorted(compatible)==[F(2),R]
    print("global lower bound for squared condition",min(compatible))


def construct():
    points=tuple(product(range(3),repeat=2))
    A={(0,0),(1,0),(2,1)}
    B={(b,a) for a,b in A}
    def block(negative):
        return [[-1 if ((u-x)%3,(v-y)%3) in negative else 1 for u,v in points]
                for x,y in points]
    p,q=block(A),block(B)
    H=[left+right for left,right in zip(p,q)]
    H.extend([-x for x in left]+list(right) for left,right in zip(zip(*q),zip(*p)))
    return H


def check_witness(path):
    x=construct()
    assert path.read_text()=="".join(" ".join(f"{u:+d}" for u in row)+"\n" for row in x)
    g=[[sum(a*b for a,b in zip(row,col))//2 for col in x] for row in x]
    assert all(g[i][j]==0 for i in range(9) for j in range(9,18))
    assert integer_spectrum(g)==(6,)*8+(9,)*2+(12,)*8
    print("explicit sign witness gives squared condition ratio 2")


if __name__=="__main__":
    reduction()
    verify_counts(Path(sys.argv[1]))
    check_witness(Path(sys.argv[2]))
