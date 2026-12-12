"""Integer checks of the overlap bounds for a shared color."""
from itertools import combinations
from pathlib import Path
import runpy

DATA=runpy.run_path(str(Path(__file__).with_name("shared-color-sum.py")))["DATA"]


def need(ok):
    if not ok:
        raise ArithmeticError("overlap bound")


def triangle(n):
    return n*(n-1)//2


def small():
    tested=0
    for p in (5,7,11,13):
        for c in range(1,p//2+1):
            for sites in combinations(range(p),c):
                # Direct counts of ordered differences.
                a=[0]*p
                for x in sites:
                    for y in sites:
                        a[(x-y)%p]+=1
                for k in range(c+1):
                    need(sum(max(0,t-k) for t in a[1:p//2+1])<=triangle(c-k))
                    if sites==tuple(range(c)):
                        need(sum(min(t,k) for t in a)==k*(2*c-k))
                tested+=1
    print("small masks",tested)


def control(p,e0,f,g):
    E=[e0>>i&1 for i in range(p)]
    C=[1-v-((f^g)>>i&1) for i,v in enumerate(E)]
    W=[v*(1 if f>>i&1 else -1) for i,v in enumerate(C)]
    delta=[(f>>i&1)-(g>>i&1) for i in range(p)]
    e,c,s=sum(E),sum(C),sum(map(abs,delta))
    def mul(a,b):
        return [sum(a[i]*b[(j-i)%p] for i in range(p)) for j in range(p)]
    def cross(a,b):
        return mul([a[-i] for i in range(p)],b)
    def parts(z):
        need(all((v+z[-i])%2==0 for i,v in enumerate(z)))
        return ([(v+z[-i])//2 for i,v in enumerate(z)],
                [(v-z[-i])//2 for i,v in enumerate(z)])
    m,a,b=cross(E,E),cross(W,W),cross(delta,delta)
    t,d=parts(cross(E,delta))
    u,v=parts(cross(W,delta))
    y=cross(E,W)
    need(mul(E,u)==mul(W,t) and not any(parts(y)[1]))
    need(c*s+sum(x*z for x,z in zip(a[1:],b[1:]))==sum(x*x+z*z for x,z in zip(u,v)))
    need(c*e+sum(x*z for x,z in zip(a[1:],m[1:]))==sum(x*x for x in y))
    need(sum(u)==0 and u[0]==0)
    if e==(p+1)//3-1:
        need(sum(j*j*x for j,x in enumerate(u))%p==0)
    for j in range(p):
        need((a[j]+c-v[j])%2==(m[j]+e-t[j])%2==0)
        need((d[j]-u[j])%2==(d[j]-y[j])%2==0)
    for k in range(c):
        need(sum(max(0,abs(x)-k) for x in a[1:p//2+1])<=triangle(c-k))
    print("relaxed",p,e,c,s)


# Rows give q, alpha, beta, r, f, g, x, k, z in the note.
CERTIFICATES=[
    (1,-1,-2,3,0,0,2,6,2),
    (1,0,0,3,0,0,2,6,2),
    (2,-3,-6,0,0,0,3,6,6),
    (2,1,2,0,0,0,3,6,6),
    (8,-57,-8,24,3,9,0,0,0),
    (14,-21,-8,42,3,3,18,0,0),
    (16,-23,-16,0,9,3,0,0,0),
    (16,-19,-8,0,9,3,0,0,0),
    (17,-58,-38,51,3,6,24,0,0),
    (25,-92,-40,9,9,12,0,0,0),
    (25,-72,-30,9,9,12,0,0,0),
    (40,-35,-40,0,9,3,54,10,108),
]


def bound(p,e,s):
    h=(p+1)//3
    n=p//2
    c=p-e-s
    tmin=e//2 if s%2 else 2
    umin=4 if e==h-1 else 2
    total=4*h*s-s*s+(2*e-h-1)*(s%2)
    need(total%2==0 and e*c%2==0 and c*s%2==0)
    total//=2
    upper=2*(total//6)
    if c>n:
        return upper
    lags=[]
    for m in range(e):
        for a in range(1-c,c):
            b=2*e-h-1-3*m-a
            if abs(b)<s:
                lags.append((a,b,(m+e)%2,(a+c)%2-a*b,m*a))
    for q,alpha,beta,r,f,g,x,k,z in CERTIFICATES:
        need(q>0 and 0<=r<=3*q and min(f,g,x,k,z)>=0)
        intercept=min(q*(b*b+a*b)-alpha*a-beta*b+r*i+f*j-g*y+
                      x*abs(a)+z*max(0,abs(a)-k) for a,b,i,j,y in lags)
        lower=n*intercept-alpha*(c//2)-beta*(s//2)+(3*q-r)*tmin
        lower+=q*(c*s//2)-f*(c*s//2-umin)-g*(e*c//2-2)
        lower-=x*triangle(c)+z*triangle(max(0,c-k))
        upper=min(upper,2*((q*total-lower)//(6*q)))
    return upper


def report():
    cases={}
    for p in (53,59):
        h=(p+1)//3
        for e in (h-1,h):
            for s in range(7,p-e-6):
                c=p-e-s
                if e==h-1 and s%2:
                    continue
                if p==53 and c%2:
                    continue
                key=p,e,s%2
                cases.setdefault(key,{})[s]=bound(p,e,s)
    for tag,rows in cases.items():
        largest=max(rows.values())
        print(*tag,largest,[s for s,v in rows.items() if v==largest])
    need({tag:max(rows.values()) for tag,rows in cases.items()}=={
        (53,17,0):166,(53,18,1):164,(59,19,0):194,(59,20,0):196,(59,20,1):196})


if __name__=="__main__":
    small()
    for sample in DATA:
        control(*sample)
    report()
