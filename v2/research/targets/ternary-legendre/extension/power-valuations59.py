"""Controls for 2-adic valuations of the period-59 power polynomials."""
from math import comb
from pathlib import Path
import runpy

base=runpy.run_path(str(Path(__file__).with_name("power-conjugates.py")))


def need(ok):
    if not ok:
        raise ArithmeticError("power valuations at period 59")


def v2(x):
    return (x&-x).bit_length()-1 if x else float("inf")


def resultant(f,g,expected):
    # Determinant of multiplication by g modulo the monic f, modulo 2^(expected+1).
    need(f[-1]==1 and len(g)<=len(f))
    n=len(f)-1
    m=1<<(expected+1)
    r=g+[0]*(n+1-len(g))
    rows=[]
    for _ in range(n):
        r=[(x-r[-1]*a)%m for x,a in zip(r,f)]
        rows.append(r[:-1])
        r=[0]+r[:-1]
    det=1
    for j in range(n):
        k=min(range(j,n),key=lambda i:v2(rows[i][j]))
        if k!=j:
            det=-det
            rows[j],rows[k]=rows[k],rows[j]
        head=rows[j]
        z=head[j]
        need(z!=0)
        unit=pow(z//(z&-z),-1,m)
        det=det*z%m
        for i in range(j+1,n):
            target=rows[i]
            need(target[j]%(z&-z)==0)
            mul=target[j]//(z&-z)*unit%m
            rows[i]=[(x-mul*y)%m for x,y in zip(target,head)]
            need(rows[i][j]==0)
    need(det==1<<expected)


def square_root(f):
    r=[1]
    for j in range(1,30):
        x=f[-1-j]-sum(r[i]*r[j-i] for i in range(1,j))
        need(x%2==0)
        r.append(x//2)
    r.reverse()
    need(f==[sum(r[i]*r[j-i] for i in range(30) if 0<=j-i<30) for j in range(59)])
    return r


def check(profile):
    need(profile[0]==(59,0,0) and all(sum(v)==59 for v in profile))
    need(all((m,f,g)==profile[-i] for i,(m,g,f) in enumerate(profile)))
    need(sum(m for m,_,_ in profile[1:])==58*19)
    need(all((f-g)%6==0 for _,f,g in profile))
    need(base["residues"](profile,156326468341437115)==29)
    d=min(v2(f-g) for m,f,g in profile)
    e=min(v2(m-19) for m,f,g in profile[1:])
    need(min(d,e)==1)
    f=base["polynomial"](profile)
    partner=[(-1)**j*sum(comb(i,j)*120**(i-j)*f[i] for i in range(j,59))
             for j in range(59)]
    cross=58*(1+e)
    resultant(f,partner,cross)
    if d==float("inf"):
        need(e==1)
        f=square_root(f)
        partner=square_root(partner)
        resultant(f,partner,29)
        disc=0
    else:
        disc=58*d
    for z in (f,partner):
        resultant(z,[i*z[i] for i in range(1,len(z))],disc)
    print("d",d,"e",e,"discriminant",disc,"degree",len(f)-1,"full resultant",cross)


def synthetic(d,e):
    # Formal integral lag counts. No word or pair is asserted for them.
    a=1<<e
    b=3<<d
    h=[(59,0,0)]+[(19,20,20)]*58
    h[1]=(19+a,(40-a+b)//2,(40-a-b)//2)
    h[-1]=(h[1][0],h[1][2],h[1][1])
    h[2]=h[-2]=(19-a,20+a//2,20+a//2)
    return h


if __name__=="__main__":
    check(base["profile"](59,215920355420459,331641921455916752))
    check(base["profile"](59,7389837786374539,378364181957090884))
    check(synthetic(1,2))
    check(synthetic(2,1))
