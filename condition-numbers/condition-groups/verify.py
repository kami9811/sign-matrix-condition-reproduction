"""Exact checks on the explicit nonabelian group-developed sign designs."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'condition10'))
from verify import characteristic_polynomial

def group_matrix(kind,ms):
    m=7 if kind==0 else 9
    def step(x):
        if kind==0:return 2*x%7
        if kind==1:return 4*x%9
        return (x%3+x//3)%3+3*(x//3)
    def sub(x,y):
        if kind<2:return (x-y)%m
        return (x%3-y%3)%3+3*((x//3-y//3)%3)
    ans=[]
    for i in range(3):
        for u in range(m):
            row=[]
            for j in range(3):
                for v in range(m):
                    z=sub(v,u)
                    for shift in range((-i)%3):z=step(z)
                    row.append(1-2*((ms[(j-i)%3]>>z)&1))
            ans.append(row)
    return ans

def gram(x):return [[sum(a*b for a,b in zip(i,j)) for j in x] for i in x]

def div(p,q):
    p=list(map(F,p));s=[]
    while p and len(p)>=len(q):
        a=p[0]/q[0];s.append(a)
        for i,b in enumerate(q):p[i]-=a*b
        p=p[1:]
    while p and not p[0]:p=p[1:]
    return s,p

def gcd(p,q):
    while q:p,q=q,div(p,q)[1]
    return [a/p[0] for a in p]

def factors(poly):
    p=list(map(F,poly));i=0
    d=gcd(p,[a*(len(p)-1-i) for i,a in enumerate(p[:-1])])
    w=div(p,d)[0];res=[]
    while len(w)>1:
        i+=1
        y=gcd(w,d)
        f=div(w,y)[0]
        if len(f)>1:res.append((i,tuple(int(a) for a in f)))
        w=y;d=div(d,y)[0]
    return res

def bordered(m,f,wa,wb,bits):
    n=2*m+f
    out=[[0]*n for _ in range(n)]
    def sign(k):return 1-2*((bits>>k)&1)
    cur=0
    for i in range(f):
        for j in range(f):
            out[i][j]=sign(cur);cur+=1
    for i in range(f):
        for j in range(2):
            for v in range(m):out[i][f+j*m+v]=sign(cur)
            cur+=1
    for i in range(2):
        for j in range(f):
            for u in range(m):out[f+i*m+u][j]=sign(cur)
            cur+=1
    for u in range(m):
        for v in range(m):
            forward=(v-u)%m; back=(u-v)%m
            out[f+u][f+v]=1-2*(wa>>forward&1)
            out[f+u][f+m+v]=1-2*(wb>>forward&1)
            out[f+m+u][f+v]=-(1-2*(wb>>back&1))
            out[f+m+u][f+m+v]=1-2*(wa>>back&1)
    return out

def four(m,masks):
    x=[[1]*(2*m+1) for _ in range(2*m+1)]
    for i in range(2):
        for j in range(2):
            for u in range(m):
                for v in range(m):
                    x[1+i*m+u][1+j*m+v]=1-2*((masks[2*i+j]>>((v-u)%m))&1)
    return x

def positive_definite(mat):
    # Sylvester's criterion. Bareiss pivots are the leading principal minors.
    mat=[row[:] for row in mat]
    old=1
    for i in range(len(mat)):
        pivot=mat[i][i]
        if pivot<=0:return False
        for j in range(i+1,len(mat)):
            for k in range(j,len(mat)):
                v,r=divmod(mat[j][k]*pivot-mat[j][i]*mat[i][k],old)
                assert r==0
                mat[j][k]=mat[k][j]=v
        old=pivot
    return True

def enclose(g,largest,den=10**6):
    n=len(g);left,right=0,n*n*den
    while right-left>1:
        mid=(left+right)//2;sgn=-1 if largest else 1
        mat=[[sgn*(den*g[i][j]-mid*(i==j)) for j in range(n)] for i in range(n)]
        if positive_definite(mat)==largest:right=mid
        else:left=mid
    return F(left,den),F(right,den)

def run():
    from math import sqrt
    tests=[(21,group_matrix(0,(3,9,90)),F(1732,1000)),
           (22,bordered(10,2,43,91,283),F(1511,1000)),
           (23,four(11,(79,477,695,1801)),F(1702,1000)),
           (27,group_matrix(2,(74,74,295)),F(1603,1000)),
           (29,four(14,(559,3503,3563,7697)),F(1666,1000)),
           (30,bordered(15,0,203,2771,0),F(1379,1000))]
    for n,x,previous_lower in tests:
        assert len(x)==n and all(set(r)<={-1,1} and len(r)==n for r in x)
        g=gram(x)
        lo=enclose(g,False);hi=enclose(g,True)
        assert lo[0]>0 and hi[1]/lo[0]<previous_lower**2
        fs=factors(characteristic_polynomial(g))
        print(n, 'kappa in', sqrt(hi[0]/lo[1]),sqrt(hi[1]/lo[0]), 'factors',fs)
if __name__=='__main__':run()
