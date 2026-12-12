"""Period 59 with winding twice the quadratic character."""
from pathlib import Path
from itertools import product
from math import gcd,prod
import json
import runpy

HERE=Path(__file__).resolve().parent
power=runpy.run_path(str(HERE/"power-conjugates.py"))


def need(test):
    if not test:
        raise ArithmeticError("character winding at 59")


def chi(t):
    return 1 if pow(t,29,59)==1 else -1


def profile(a):
    return [(59,0,0)]+[(19+2*t,20-t+3*chi(s),20-t-3*chi(s))
                        for s,t in enumerate(a[1:],1)]


def norm(a):
    f=power["polynomial"](profile(a))
    n,r=divmod(f[0],3**58)
    need(r==0 and n>0)
    return n


def mul(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c-b*d


def at_three(a):
    # Evaluate the 29-factor product with a primitive 59th root in characteristic 3.
    # Work modulo 1+Z+...+Z^58 even though it need not be irreducible here.
    u=[1]+[0]*58
    for k in range(1,30):
        v=[20*x for x in u]
        for s,t in enumerate(a):
            if t:
                for j,x in enumerate(u):
                    v[(j+s*k)%59]+=t*x
        u=[(x-v[-1])%3 for x in v]
    need(not any(u[1:]) and u[0]!=0)
    return u[0]


def roots(a,q):
    def prim(p):
        for b in range(2,q):
            y=pow(b,(q-1)//p,q)
            if y!=1:
                need(pow(y,p,q)==1)
                return y
        raise ArithmeticError("root missing")
    w,z=prim(3),prim(59)
    G=sum(chi(j)*pow(z,j,q) for j in range(1,59))%q
    need((G*G+59)%q==0)
    h=[i for i in range(1,59)
       if (20+sum(t*pow(z,i*s,q) for s,t in enumerate(a) if t)
           +(2*w+1)*chi(i)*G)%q==0]
    need(len(h)==1)
    return w,chi(h[0])*G%q


shortest=runpy.run_path(str(HERE/"quadratic-norm.py"))["shortest"]


def split(a,n,factors,orientations=None):
    from flint import fmpz
    need(prod(q for q,x,y in factors)==n)
    need(all(q%177==1 and q>1 and fmpz(q).is_prime() for q,x,y in factors))
    need(len(set(q for q,x,y in factors))==len(factors))
    choices=[]
    for q,x,y in factors:
        need(x*x-x*y+y*y==q)
        w,r=roots(a,q)
        if (x+w*y)%q:
            x,y=x-y,-y
        need((x+w*y)%q==0)
        choices.append(((x,y,r),(x-y,-y,-r)))
    want=at_three(a)
    passes=[0,0,0]
    for pick in product(*choices):
        z=(1,0)
        for x,y,_ in pick:
            z=mul(z,(x,y))
        for unit in ((1,0),(0,1),(-1,-1),(-1,0),(0,-1),(1,1)):
            x,y=mul(z,unit)
            if (x%59,y%59)!=(0,58):
                continue
            passes[0]+=1
            if (x+y)%3!=want:
                continue
            passes[1]+=1
            r=sum(u*(n//q)*pow(n//q,-1,q) for (_,_,u),(q,_,_) in zip(pick,factors))%n
            if shortest(59,n,r)==1:
                passes[2]+=1
                if orientations is not None:
                    orientations.add(r)
    return passes


def check():
    need(chi(58)==-1 and len({pow(2,j,59) for j in range(58)})==58)
    # (20-sqrt(177))^2 = 577-40*sqrt(177) lies strictly between 44 and 45.
    need(532**2<40**2*177<533**2)
    data=json.loads((HERE/"character-winding59.json").read_text())
    seen=set()
    for record in data:
        j,u,sign=(record[key] for key in ("j","u","sign"))
        need(1<=j<=14 and j not in seen and sign in (-1,1))
        seen.add(j)
        v=pow(2,j,59)
        need(u==min(v,59-v))
        a=[0]*59
        a[1]=a[58]=sign
        a[u]=a[59-u]=-sign
        n=norm(a)
        need(n==record["n"])
        if "d" in record:
            d=record["d"]
            need(d>1 and n%d==0 and gcd(n//d,d)==gcd(d,177)==1 and d%177!=1)
            print(j,u,sign,"divisor",d)
        else:
            passes=split(a,n,record["split"])
            need(record["passes"]==passes and passes[2]==0)
            print(j,u,sign,"orientations",passes)
    need(seen==set(range(1,15)))
    print("all 14 cases")


if __name__=="__main__":
    check()
