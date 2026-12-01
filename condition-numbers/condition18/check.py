"""Exact completion of the order-18 Rayleigh-witness census."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
import sys

from analyse import char, matrix

R = F(17, 8)



# Byte order is the output order of stock geng 2.9.1 and of analyse.py grow.
CENSUS_FILES = {
    "input8.g6": (1044, "3c9d236c155206869769a6fdec67a879f31a8e1b5b772d765d384449fa6b5882"),
    "input9.g6": (12346, "6b740e1c1ec4f6c7d5539e2e236da0f1ad6aa3120d534590b0ea1f09ddc0b345"),
    "input10.g6": (274668, "ce9c5d4d27c8e55de5f0c6348ec781a650382e16bdff26b6c3418fa00a9cfcf9"),
    "11-input.g6": (512, "da20448981894b361255609ac3486fc6271aef06bdcf1aff5cdf4571f3fb5874"),
    "8.g6": (3, "059b2d8b8317bd74b478ce1d19c8f720a214f933426a4e1af1ee810e57a9f8ca"),
    "9.g6": (2, "ff76b75b6ad0ab6af625599287540396bd3a46b1927f9866cffc05f2803047ac"),
    "10.g6": (1, "9cd586d716e937222c9d847a5959c402b3f3a7633ecfa468033d123eed24f6de"),
    "11.g6": (0, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
}


def check_census_file(path):
    data = path.read_bytes()
    expected_count, expected_digest = CENSUS_FILES[path.name]
    count = len(data.splitlines())
    if count != expected_count or sha256(data).hexdigest() != expected_digest:
        raise SystemExit(
            f"{path.name}: expected {expected_count} records and SHA-256 "
            f"{expected_digest}, got {count} and {sha256(data).hexdigest()}"
        )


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
    directory = Path(sys.argv[1])
    for name in CENSUS_FILES:
        check_census_file(directory / name)
    reduction()
    verify_counts(directory)
    check_witness(Path(sys.argv[2]))
