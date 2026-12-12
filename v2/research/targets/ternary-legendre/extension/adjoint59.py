"""A row and its conjugate reflection at a common shift on both factors at 59."""
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
phase=runpy.run_path(str(HERE/"even-phase59.py"))
spec=phase["spec"]
F=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"](59)
rho=F.mul(phase["RHO"],1)
J=F.J
scale=spec["SCALE"]
cosine=spec["physical_grid"](59)


def need(x):
    if not x:
        raise ArithmeticError("adjoint alignment at 59")


def profile(w,a,b):
    need(0<a<J and 0<b<J and not a&b)
    need(a.bit_count()==w and b.bit_count()==20)
    need(w==20 or not b&((J^a)&-(J^a)))
    x,y=F.mul(a,1),F.mul(b,1)
    need(F.star(x)==F.mul(rho,x))
    z=y^F.star(x)
    need(F.star(z)==F.mul(rho,z))
    for u in (y^F.mul(rho,x),y^F.mul(rho^1,x)):
        need(u and F.star(u)==F.mul(rho,u))
    bits=sum((((a>>pow(4,j,59))^(a>>(-pow(4,j,59)%59)))&1)<<j for j in range(29))
    need(bits==min(((bits<<j)&((1<<29)-1))|(bits>>(29-j)) for j in range(29)))
    word=tuple(0 if a>>j&1 else 1 if b>>j&1 else 2 for j in range(59))
    pos=spec["directed"](59,word)
    values=[59*scale+sum(q*cosine[(3*k*s+59*d)%177]
            for s,row in enumerate(pos,1) for d,q in enumerate(row)) for k in range(1,59)]
    peak=max(values)
    lo=(peak-1711)*10**7//scale
    hi=(peak+1711)*10**7//scale+1
    need(lo<hi<132*10**7 and (lo>120*10**7 or hi<120*10**7))
    return [lo,hi,values.index(peak)+1,a,b]


def audit(w,out):
    need(w in (19,20))
    d,r=out["D"],out["R"]
    lost,=out["I"]
    count,reps,size,balanced,hits,checksum=out["S"]
    need(len(d)==30 and count==29*reps and reps==lost+sum(d))
    need(lost>=0 and min(d)>=0 and size==sum(n<<i for i,n in enumerate(d)))
    need(len(r)==59 and min(r)==r[0]==0 and hits+sum(r)==balanced<=size)
    rows=out["hits"]
    need(rows==sorted(rows) and hits==len(rows)==len(set(map(tuple,rows))))
    need(hits>0 and 0<=checksum<1<<64)
    return sorted(profile(w,*row) for row in rows)


def review(data):
    phase["constants"]()
    mate=runpy.run_path(str(HERE/"shift-ratio.py"))
    mate["configure"](59)
    need(set(data)=={"19","20","certificates"})
    certs={r["n"]:r for r in data["certificates"]}
    need(len(certs)==len(data["certificates"])==3)
    used=set()
    for w in (19,20):
        out=data[str(w)]
        powers=audit(w,out)
        low=[row for row in powers if row[1]<120*10**7]
        need(len(low)==(2 if w==19 else 1))
        print(w,out["S"],"below 120",len(low))
        for lo,hi,k,a,b in low:
            if w==20:
                a,b=J^a^b,a
            n,real=mate["complement_norm"](a,b)
            need(not real and n in certs and n not in used)
            need(set(certs[n])=={"n","divisor"})
            need(mate["exclusion"](w,a,b,certs)==n)
            used.add(n)
            print(lo,hi,k,certs[n]["divisor"])
    need(used==set(certs))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scan",type=Path)
    ap.add_argument("--direct",type=Path)
    ap.add_argument("--compare",type=Path,default=HERE/"adjoint59.json")
    args=ap.parse_args()
    data=json.loads(args.compare.read_text())
    review(data)
    for binary,alt in ((args.scan,False),(args.direct,True)):
        if binary:
            for w in (19,20):
                need(phase["scan"](binary,alt,w)==data[str(w)])
            print(binary,"both weights reproduced")
