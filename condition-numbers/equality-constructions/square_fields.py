"""Build paired half-ray sign words and replay their exact autocorrelations."""

from math import isqrt
import sys


class Field:
    """F_p[t]/(t^2-d); integers x+p*y encode x+y*t."""

    def __init__(self, p, d=None):
        assert p > 2 and all(p % i for i in range(2,isqrt(p)+1))
        self.p = p
        self.q = p*p
        self.residues = {a*a % p for a in range(1,p)}
        self.d = min(i for i in range(1,p) if i not in self.residues) if d is None else d % p
        assert self.d != 0 and self.d not in self.residues

    def add(self, a, b):
        p = self.p
        return ((a//p+b//p)%p)*p+(a%p+b%p)%p

    def mul(self, a, b):
        p = self.p
        x,y = a%p,a//p
        z,w = b%p,b//p
        return ((x*w+y*z)%p)*p+(x*z+self.d*y*w)%p

    def chi_base(self, x):
        if x % self.p == 0:
            return 0
        return 1 if x % self.p in self.residues else -1

    def powers(self, a, degree):
        out=[1]
        for _ in range(degree-1):
            out.append(self.mul(out[-1],a))
        return out

    def primitive(self):
        for a in range(2,self.q):
            factors = []
            remaining = self.q-1
            b = 2
            while b*b <= remaining:
                if remaining % b == 0:
                    factors.append(b)
                    while remaining % b == 0:
                        remaining //= b
                b += 1
            if remaining != 1:
                factors.append(remaining)
            if all(self.pow(a,(self.q-1)//r) != 1 for r in factors):
                return a
        raise ValueError("expected an irreducible modulus")

    def pow(self, base, exponent):
        value=1
        while exponent:
            if exponent%2:
                value=self.mul(value,base)
            base=self.mul(base,base)
            exponent//=2
        return value

    def line_matrix(self,u,v):
        x,y=u%self.p,u//self.p
        z,w=v%self.p,v//self.p
        return self.chi_base(x*w-y*z)


def construct(p):
    f=Field(p)
    assert p % 4 == 1
    g=f.primitive()
    v=f.mul(f.d,f.mul(g,g))
    size=(p+1)//2
    assert f.pow(v,size)<p and f.chi_base(f.pow(v,size))==1
    plus=f.powers(v,size)
    minus=[f.mul(g,u) for u in plus]
    r=sum(f.line_matrix(plus[0],u) for u in plus)
    s=sum(f.line_matrix(plus[0],u) for u in minus)
    assert r%2==0 and s%2!=0 and r*r+s*s==p
    a,b = [1]+[0]*(f.q-1),[1]+[0]*(f.q-1)
    for i,u in enumerate(plus):
        sign = 1 if i % 2 == 0 else -1
        for t in range(1,p):
            x=f.mul(t,u)
            assert not a[x]
            a[x]=b[x]=sign
    for u in minus:
        for t in range(1,p):
            x=f.mul(t,u)
            assert not a[x]
            a[x]=f.chi_base(t)
            b[x]=-a[x]
    return f,a,b,abs(r),abs(s)


def verify(f,a,b,coeff):
    q=f.q
    assert len(a)==len(b)==q and set(a)<= {-1,1} and set(b)<= {-1,1}
    squares={f.mul(x,x) for x in range(1,q)}
    assert len(squares)==(q-1)//2
    chars=[0]+[1 if x in squares else -1 for x in range(1,q)]
    for lag in range(q):
        value=0
        check=0
        for i in range(q):
            j=f.add(i,lag)
            value+=a[i]*a[j]+b[i]*b[j]
            check+=chars[i]*chars[j]
        assert value==(2*q if lag==0 else 2*coeff*chars[lag]),(q,lag,value)
        assert check==(q-1 if lag==0 else -1),(q,lag,check)


def replay_121():
    f=Field(11,-1)
    masks=(2252373463663924168866169394781028352,2119255871956429575868265330008319428)
    signs=[[1-2*((mask>>i)&1) for i in range(f.q)] for mask in masks]
    assert all(sum(row)==11 for row in signs)
    verify(f,*signs,1)
    print("p=11, order 242, squared condition 6/5, exact support replay")


if __name__=='__main__':
    for p in (list(map(int,sys.argv[1:])) or [5,13,17,37]):
        f,a,b,r,s=construct(p)
        verify(f,a,b,s*s)
        print(f"p={p}, order {2*f.q}, legs {r},{s}, squared condition {(p+s*s)}/{(p-s*s)}",flush=True)
    replay_121()
