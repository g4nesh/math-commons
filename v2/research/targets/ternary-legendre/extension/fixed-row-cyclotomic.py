"""Exclude the last fixed row from the radius-four neighborhood by norms."""
import json
from math import prod
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
fixed=runpy.run_path(str(HERE/"fixed-row-mates.py"))
cy=runpy.run_path(str(HERE/"cyclotomic-norm.py"))
need=cy["need"]


def target53(s):
    # Relative norm of the desired normalized power of a mate.
    p=len(s)
    need(p==53 and [s.count(c) for c in "012"]==[17,18,18])
    f=[int(c!="0") for c in s]
    g=[int(c=="2") for c in s]
    a,b=[],[]
    for i in range(p):
        u=36*int(i==0)
        v=0
        for j in range(p):
            t=(j-i)%p
            u-=f[j]*(f[t]-g[t])+g[j]*g[t]
            v-=g[j]*f[t]-f[j]*g[t]
        a.append(u)
        b.append(v)
    return [sum(a[j]*(a[i-j]-b[i-j])+b[j]*b[i-j] for j in range(p))
            for i in range(p)]


def check():
    fixed["inspect_rows"]()
    row=fixed["ANCHOR"]
    data=json.loads((HERE/"fixed-row-mates-data.json").read_text())
    factors=[(int(t),e) for t,e in data[row]["primes"]]
    need(len(factors)==3 and all(e==1 for t,e in factors))
    primes=[q for q,e in factors]
    n=prod(primes)
    need(fixed["complement_norm"](row)==n)
    need(len(fixed["joint"](row,factors))==2)
    need(cy["excludes"](target53(row),n,primes,verbose=True))
    print("all 66 fixed rows excluded by norms")


if __name__=="__main__":
    check()
