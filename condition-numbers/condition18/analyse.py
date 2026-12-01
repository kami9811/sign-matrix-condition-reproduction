"""Exact rooted graph6 operations and characteristic polynomials."""

import sys
from pathlib import Path


def decode(text):
    n = ord(text[0]) - 63
    bits = []
    for character in text[1:]:
        v = ord(character) - 63
        bits.extend((v >> k) & 1 for k in range(5,-1,-1))
    return n, bits[:n*(n-1)//2]


def encode(n,bits):
    bits = bits + [0]*((-len(bits))%6)
    return chr(n+63)+"".join(chr(63+sum(bits[i+j]<<(5-j) for j in range(6)))
                            for i in range(0,len(bits),6))


def matrix(raw):
    n,bits=decode(raw)
    g=[[9 if i==j else 1 for j in range(n+1)] for i in range(n+1)]
    k=0
    for j in range(2,n+1):
        for i in range(1,j):
            g[i][j]=g[j][i]=1-2*bits[k]
            k+=1
    return g


def char(g):
    n=len(g)
    a=[[int(i==j) for j in range(n)] for i in range(n)]
    out=[1]
    for k in range(1,n+1):
        a=[[sum(x*y for x,y in zip(row,col)) for col in zip(*g)] for row in a]
        t=sum(a[i][i] for i in range(n))
        assert t%k==0
        coefficient=-t//k
        out.append(coefficient)
        for i in range(n):
            a[i][i]+=coefficient
    return out


def main():
    mode=sys.argv[1]
    for path in map(Path,sys.argv[2:]):
        for raw in path.read_text().splitlines():
            n,bits=decode(raw)
            if mode=="grow":
                for mask in range(1<<n):
                    print(encode(n+1,bits+[mask>>i&1 for i in range(n)]))
            else:
                poly=char(matrix(raw))
                print(n+1,raw,poly,(-1)**(n+1)*poly[-1])


if __name__=="__main__":
    main()
