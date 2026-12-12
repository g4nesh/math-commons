"""Rational ranks of power lists at 59, using exact cyclotomic coordinates."""
from math import gcd
from pathlib import Path
import runpy

profile=runpy.run_path(str(Path(__file__).with_name("power-conjugates.py")))["profile"]


def need(test):
    if not test:
        raise ArithmeticError("power relations")


def chi(s):
    return 1 if pow(s,29,59)==1 else -1


def rank(rows):
    # Integer elimination with content removal.
    pivots={}
    for row in rows:
        while any(row):
            j=next(i for i,x in enumerate(row) if x)
            if j not in pivots:
                pivots[j]=row
                break
            old=pivots[j]
            row=[old[j]*u-row[j]*v for u,v in zip(row,old)]
            content=gcd(*row)
            if content:
                row=[x//content for x in row]
    return len(pivots)


def coordinates(h,k):
    # At frequency k, lag s contributes to zeta^(ks).
    # Replace 1 by minus the sum of all nontrivial powers of zeta.
    row=[0]*116
    for s,(m,f,g) in enumerate(h[1:],1):
        j=k*s%59-1
        row[j]=m-g-59
        row[58+j]=f-g
    return row


def check(name,h,want):
    need(h[0]==(59,0,0) and len(h)==59)
    need(all((m,g,f)==h[-s] and m+f+g==59 and (f-g)%3==0
             for s,(m,f,g) in enumerate(h)))
    need(sum(m for m,f,g in h[1:])==19*58)
    twist=[chi(s)*(f-g)//3 for s,(m,f,g) in enumerate(h) if s]
    expected=29+28*int(len(set(twist))>1)+int(sum(twist)!=0)
    X=[coordinates(h,k) for k in range(1,59)]
    comp=[(59,0,0)]+[(38-m,40-f,40-g) for m,f,g in h[1:]]
    Y=[coordinates(comp,k) for k in range(1,59)]
    constant=[-120]*58+[0]*58
    need(all([u+v for u,v in zip(a,b)]==constant for a,b in zip(X,Y)))
    need([sum(col) for col in zip(*X)]==[29*x for x in constant])
    need(rank(X[:29])==29)
    need(rank(X)==rank(X+Y)==expected==want)
    signed=[sum(chi(k)*z for k,z in enumerate(col,1)) for col in zip(*X)]
    need(bool(any(signed))==bool(sum(twist)))
    print(name,"twisted sum",sum(twist),"rank",expected)


def character_counts():
    # Formal directed counts, with no assertion of realization.
    h=[(59,0,0)]
    for s in range(1,59):
        m=19+2*((s in (1,58))-(s in (2,57)))
        f=(59-m+6*chi(s))//2
        h.append((m,f,59-m-f))
    return h


if __name__=="__main__":
    need(chi(58)==-1 and {pow(2,j,59) for j in range(58)}==set(range(1,59)))
    need(3*2**2*59<=40**2<3*4**2*59)
    check("real",profile(59,7389837786374539,378364181957090884),29)
    check("formal character",character_counts(),30)
    check("quadratic relation",profile(59,215920355420459,331641921455916752),57)
    check("independent",profile(59,383328242795553282,193092041558251832),58)
