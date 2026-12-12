"""Binary phases, orbit counts and direct affine controls."""
from math import isqrt,prod
from pathlib import Path
import runpy

DATA=runpy.run_path(str(Path(__file__).with_name("shared-color-sum.py")))["DATA"]


def need(ok):
    if not ok:
        raise ArithmeticError("phase control")


def order(a,q):
    v=1
    for i in range(1,q+1):
        v=v*a%q
        if v==1:
            return i
    raise ArithmeticError("nonunit")


def classify(p,factors):
    n=p//2
    size=2**n+1
    need(prod(factors)==size and order(2,p)==p-1)
    for q in factors:
        need(all(q%j for j in range(2,isqrt(q)+1)))
    short=[q for q in factors if q!=p and order(2,q)!=p-1]
    need(short==[5 if p==53 else 3])
    # At 53 remove the subgroup of order 785 and the disjoint
    # set of elements of exact order 1613 in the quotient by shifts.
    subgroup=785 if p==53 else 3
    need(subgroup%short[0]==0 and size%(p*subgroup)==0)
    if p==53:
        need(1613 in factors and size==p*subgroup*1613)
        need((1613-1)//(p-1)==31 and (1613-1)*p==85436)
    free=size-p*(subgroup+(1613-1 if p==53 else 0))
    need(free%(p*(p-1))==0)
    print("counts",p,free,free//(p*(p-1)),2**(n+1)-2,(2**(n+1)-2)*p*(p-1))


class Binary:
    def __init__(self,p):
        self.p,self.all=p,2**p-1

    def rotate(self,a,j):
        return ((a<<j)&self.all)|(a>>(self.p-j))

    def mul(self,a,b):
        r=0
        while b:
            r^=self.rotate(a,(b&-b).bit_length()-1)
            b&=b-1
        return r

    def power(self,a,k):
        r=1
        while k:
            if k&1:
                r=self.mul(r,a)
            k//=2
            a=self.mul(a,a)
        return r

    def phase(self,a):
        # Star acts as the (2^n)th power. Keep the odd lift.
        if not a.bit_count()%2:
            a^=self.all
        return self.power(a,2**(self.p//2)-1)

    def dilate(self,a,j):
        return sum(1<<(i*j%self.p) for i in range(self.p) if a>>i&1)


def example(p,e,f,g):
    r=Binary(p)
    s=f^g
    c=r.all^e^s
    u=r.phase(e)
    need(u==r.phase(c)==r.phase(s))
    for a in (e,c,s,e^c,c^s,s^e):
        need(r.mul(u,a)==r.dilate(a,-1))
    # Primitive X has coordinates F,E in the basis 1,omega.
    # The adjoint of Y has coordinates (E+G)*,E*.
    need(r.mul(u,f)^r.dilate(e^g,-1) in (0,r.all))
    print("relaxed",p,e.bit_count(),u)


def small():
    p=19
    r=Binary(p)
    u=r.power(11,(2**18-1)//27)
    need(order(2,p)==18 and order(2,27)==18 and r.power(u,27)==1 and r.power(u,9)!=1)
    fixed=[x for x in range(1,r.all) if r.mul(u,x)==r.dilate(x,-1)]
    need(len(fixed)==1022)
    seen=set()
    for a in fixed:
        for j in range(1,p):
            b=r.dilate(a,j)
            for t in range(p):
                val=r.rotate(b,t)
                need(val not in seen)
                seen.add(val)
    need(len(seen)==349524)
    print("affine images",p,len(fixed),len(seen))


if __name__=="__main__":
    classify(53,[5,53,157,1613])
    classify(59,[3,59,3033169])
    for data in DATA:
        example(*data)
    small()
