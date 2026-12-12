"""Even windings with small common binary phase at period 59."""
from pathlib import Path
from functools import cache
import runpy
import json
import argparse
import subprocess

HERE=Path(__file__).resolve().parent
lib=runpy.run_path(str(HERE/"even-windings53.py"))
spec=runpy.run_path(str(HERE/"one-split-spectrum.py"))
J=(1<<59)-1
RHO=420134283961986372
SCALE=1<<36


def need(x):
    if not x:
        raise ArithmeticError("even-phase59 validation")


@cache
def roots():
    # Bound each coordinate about the grid midpoint with rational Taylor intervals.
    lo,hi=lib["pi_interval"](56)
    table=[]
    for j in range(89):
        theta=j*(lo+hi)/177
        eps=j*(hi-lo)/177
        values=[]
        for s in (False,True):
            a,b=lib["taylor"](theta,s,56)
            x=round((a-eps)*SCALE)
            need(round((b+eps)*SCALE)==x)
            values.append(x)
        table.append(tuple(values))
    return table+[(x,-y) for x,y in table[:0:-1]]


def grid():
    return "".join(f"{x} {y}\n" for x,y in roots()).encode()

def profile(A,B):
    need(0<A<J and 0<B<J and not A&B and A.bit_count()==19 and B.bit_count()==20)
    need(not (B & ((J^A)&-(J^A))))
    F=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"](59)
    rho=F.mul(RHO,1)
    for x in (A,B,J^A^B):
        need(F.star(x)==F.mul(rho,x))
    bits=sum((((A>>pow(4,j,59))^(A>>(-pow(4,j,59)%59)))&1)<<j for j in range(29))
    need(bits==min(((bits<<j)&((1<<29)-1))|(bits>>(29-j)) for j in range(29)))
    word=tuple(0 if A>>j&1 else 1 if B>>j&1 else 2 for j in range(59))
    pos=spec["directed"](59,word)
    need(all(m%2==1 and (f-g)%6==0 for m,f,g in pos))
    scale=spec["SCALE"]
    table=spec["physical_grid"](59)
    vals=[59*scale+sum(q*table[(3*k*s+59*d)%177]
          for s,row in enumerate(pos,1) for d,q in enumerate(row)) for k in range(1,59)]
    peak=max(vals)
    lo=(peak-1711)*10**7//scale
    hi=(peak+1711)*10**7//scale+1
    return [lo,hi,vals.index(peak)+1,A,B]

def constants():
    k=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"](59)
    squares={i*i%59 for i in range(1,59)}
    need(RHO==sum(1<<i for i in range(1,59) if i not in squares))
    x=k.mul(RHO,1)
    need(k.star(x)==k.mul(x,x)==x^1 and k.norm(x)==1)
    need({pow(4,i,59) for i in range(29)}==squares)
    q=3033169
    need((1<<29)+1==3*59*q and all(q%j for j in range(2,1743)))
    need(len({pow(2,i,q) for i in range(58)})==58 and pow(2,58,q)==1)
    need(k.power(x,3)==1 and x!=1)
    need(spec["SCALE"]==SCALE and len(roots())==177)


def scan(binary,alt,weight=None):
    data=grid() if not alt else (" ".join(map(str,spec["physical_grid"](59)))+"\n").encode()
    cmd=[str(binary.resolve()),"132"]
    if weight is not None:
        need(weight in (19,20))
        cmd.append(str(weight))
    rows=subprocess.check_output(cmd,input=data).decode().splitlines()
    out={"hits":[]}
    for line in rows:
        tag,*parts=line.split()
        values=[int(x) for x in parts]
        if tag=="H":
            out["hits"].append(values)
        else:
            need(tag in ("DRSI" if weight is not None else "DRS") and tag not in out)
            out[tag]=values
    out["hits"].sort()
    return out


def audit(out):
    constants()
    d=out["D"]
    r=out["R"]
    count,reps,size,balanced,hits,checksum=out["S"]
    need(len(d)==30 and count==29*reps and reps==sum(d))
    need(size==sum(n<<i for i,n in enumerate(d)))
    need(len(r)==59 and not r[0] and hits+sum(r)==balanced<=size)
    need(out["hits"]==sorted(out["hits"]) and hits==len(out["hits"])==len(set(map(tuple,out["hits"]))))
    need(hits>0 and 0<=checksum<1<<64)
    powers=sorted(profile(*row) for row in out["hits"])
    need(all(120*10**7<lo<hi<132*10**7 for lo,hi,*_ in powers))
    need(powers[0][1]<powers[1][0])
    return {"peak":powers[0],"next":powers[1],"summary":out["S"]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scan",type=Path)
    ap.add_argument("--direct",type=Path)
    ap.add_argument("--write",type=Path)
    ap.add_argument("--compare",type=Path)
    args=ap.parse_args()
    graphs=[]
    if args.compare:
        graphs.append(json.loads(args.compare.read_text()))
    for file,alt in [(args.scan,False),(args.direct,True)]:
        if file:
            graphs.append(scan(file,alt))
    need(graphs and all(out==graphs[0] for out in graphs))
    result=audit(graphs[0])
    if args.write:
        need(args.scan and args.direct)
        args.write.write_text(json.dumps(graphs[0],sort_keys=True,indent=2)+"\n")
    print(json.dumps(result,sort_keys=True))
