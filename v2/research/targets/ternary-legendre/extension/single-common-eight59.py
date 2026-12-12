"""Single skew of magnitude eight. Check a Toeplitz constraint for every candidate."""
from argparse import ArgumentParser
from collections import Counter
from math import isqrt
from pathlib import Path
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
C = runpy.run_path(str(HERE/"single-common59.py"))
P,H,K,S,ERR,need = [C[n] for n in ("P","H","K","SCALE","ERR","need")]
T = 10**5
A = 8


def counts(n):
    # Independently count all 29-tuples by square sum and first moment.
    ways = Counter({(0,0):1})
    for j in K:
        new = Counter()
        for (c,m),count in ways.items():
            for d in range(-isqrt(n-c),isqrt(n-c)+1):
                new[c+d*d,(m+j*d)%P] += count
        ways = new
    return [sum(ways[c,j] for j in (0,3,P-3))//2 for c in range(1,n+1)]


def select(exe,a,s):
    run = subprocess.run([exe,str(a)],input=" ".join(map(str,s))+"\n",text=True,
                         check=True,capture_output=True,close_fds=False)
    rows = []
    tally = Counter()
    for line in run.stdout.splitlines():
        cost,*terms = line.split()
        v = [tuple(map(int,t.split(":"))) for t in terms]
        need(v[0][1]>0 and all(i in K and d!=0 for i,d in v) and
             [i for i,d in v]==sorted(set(i for i,d in v)),"normal form")
        need(sum(d*d for i,d in v)==int(cost) and sum(i*d for i,d in v)%P in (0,3,P-3),"moments")
        tally[int(cost)] += 1
        rows.append(tuple(v))
    n = (2*H*H*(P-1))//(P*a*a)-3
    total = counts(n)
    need(len(rows)==len(set(rows)) and all(1<=i<=n for i in tally),"list")
    need([list(map(int,line.split())) for line in run.stderr.splitlines()]==
         [[i+1,t,tally[i+1]] for i,t in enumerate(total)],"enumeration counts")
    print("a",a,"examined",total,"total",sum(total),"retained",dict(sorted(tally.items())))
    return rows


def upper(v,s):
    out = []
    for k in K:
        z = sum(d*s[k*i%P] for i,d in v)
        b = max(0,abs(z)-ERR*sum(abs(d) for i,d in v))
        m = H*H*S*S-A*A*(3*(s[k]-ERR)**2+b*b)
        need(m>=0,"screen")
        x = (s[k]+ERR)**2
        num = 2*T*(H*S+isqrt(m)+1)*x
        den = S*(3*x+b*b)
        q = (num+den-1)//den
        need(0<q<=27*T,"upper bound")
        out.append(q)
    return out


def envelope(v,e,s):
    u = upper(v,s)
    # Approximate the inverse Fourier coefficients of the inflated spectrum.
    y = [(e*e*T+2*sum(u))//P + 2*P]
    for j in K:
        z = sum(t*(S*S-2*s[(30*j*k)%P]**2) for k,t in enumerate(u,1))
        y.append((e*e*T*S*S+2*z)//(P*S*S))
    return y


def extend(triangle,column):
    # Append one row to a positive definite matrix by fraction-free elimination.
    row = list(column)
    den = 1
    for i,old in enumerate(triangle):
        pivot = old[i]
        for j in range(i+1,len(row)):
            other = triangle[j][i] if j<len(triangle) else row[i]
            row[j],rem = divmod(pivot*row[j]-row[i]*other,den)
            need(rem==0,"inexact elimination")
        den = pivot
    return row


def search(y,e):
    levels = Counter()
    d0 = y[0]-e*T
    if d0<=0:
        return levels
    def descend(lags,triangle):
        j = len(lags)
        levels[j-1] += 1
        if j==30:
            values = [(q-r)//T for q,r in zip(y,lags)]
            total = sum(values[1:])
            need(total!=e*(e-1)//2,"unresolved sequence")
            print("full length",values,"sum",total,"required",e*(e-1)//2)
            return
        # Positive principal minors of sizes two and j+1 are necessary.
        start = max(0,(y[j]-d0)//T+1)
        stop = min(e,(y[j]+d0-1)//T)
        for c in range(start,stop+1):
            x = y[j]-T*c
            row = extend(triangle,[x,*reversed(lags)])
            if row[-1]>0:
                descend(lags+[x],triangle+[row])
    descend([d0],[[d0]])
    return levels


def independent(y,e):
    # Integer Levinson recurrence. Try all e+1 next counts, even outside
    # the two-by-two bounds, and compare the population at each depth.
    levels = Counter()
    d = y[0]-T*e
    if d<=0:
        return levels

    def divide(a,b):
        q,r = divmod(a,b)
        need(not r,"nonintegral recurrence")
        return q

    def step(r,c,p,q):
        m = len(c)
        levels[m] += 1
        if m==29:
            need(sum((b-u)//T for b,u in zip(y[1:],r[1:]))!=e*(e-1)//2,
                 "check complete sequence")
            return
        pred = sum(j*v for j,v in zip(c,r[:0:-1]))
        for j in range(e+1):
            x = y[m+1]-T*j
            residual = x*p-pred
            if abs(residual)<q:
                coeffs = [divide(k*q-l*residual,p) for k,l in zip(c,c[::-1])]
                step(r+[x],coeffs+[residual],q,divide(q*q-residual**2,p))

    step([d],[],1,d)
    return levels


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    exe = p.parse_args().binary.resolve()
    s = C["sine_table"]()
    control = select(exe,10,s)
    need(control==[((3,1),),((27,1),(29,1))],"magnitude ten")
    cases = select(exe,A,s)
    tally = Counter()
    levels = Counter()
    for v in cases:
        for e in ([19,20] if sum(i*d for i,d in v)%P==0 else [20]):
            y = envelope(v,e,s)
            tally[e]+=1
            local = search(y,e)
            need(local==independent(y,e),"Toeplitz counts")
            levels.update(local)
    need(len(cases)==42 and sum(tally.values())==52 and sum(levels.values())==2646 and levels[29]==1,"coverage")
    print("sizes",dict(tally),"by depth",dict(sorted(levels.items())))


if __name__=="__main__":
    main()
