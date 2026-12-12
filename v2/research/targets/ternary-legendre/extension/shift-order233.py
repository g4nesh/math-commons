"""Test order 233 without shifts at period 59."""
from pathlib import Path
import argparse
from itertools import combinations
import gzip
import json
import runpy
import subprocess
from math import comb

HERE=Path(__file__).resolve().parent
F=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"](59)
rho=F.mul(1,420134283961986372)
base=runpy.run_path(str(HERE/"shift-ratio.py"))
need=base["need"]


def lifts():
    g=F.power(11,((1<<58)-1)//233)
    need(g!=1 and F.power(g,233)==1 and F.star(g)==g)
    need(rho!=1 and F.power(rho,3)==1 and F.star(rho)==(rho^1))
    left=set(range(1,233))
    while left:
        j=min(left)
        orbit={a*j*pow(2,k,233)%233 for k in range(29) for a in (1,-1)}
        need(orbit<=left and len(orbit)==58)
        left-=orbit
        t=F.power(g,j)
        z=rho^F.div(1,1^t)
        w=z^(F.J if z.bit_count()%2 else 0)
        need(z^F.star(z)==1 and w.bit_count()==30 and w%2==1)
        need(F.mul(1,w)==z and F.div(z^rho^1,z^rho)==t)
        yield j,w


graphs=list(lifts())
need(len(graphs)==len(set(g for j,g in graphs))==4)
cases=[(w,i,j,g) for w in (19,20) for i,(j,g) in enumerate(graphs)]
CUTS=((18,24),(17,24))


def select(case):
    w,i,j,g=cases[case]
    base["configure"](59,(v for _,v in graphs),w)
    return w,i,j,g


def run(binary,case,h,r,m,fds=()):
    w,i,j,g=cases[case]
    n,_=base["plan"](h,r)[m]
    data=(str(g)+"\n").encode()+base["grid"]()
    return subprocess.check_output([str(binary.resolve()),*map(str,[i,h,r,m,0,n])],
                                   input=data,pass_fds=fds)


def parse(raw,case,h,r,m):
    w,i,j,g=cases[case]
    info,discard,hits=base["parse"](raw,i,h,r,m)
    powers=[]
    for a,b in hits:
        x=base["peak"](i,a,b)
        need(x[1]<1320000000 and (x[0]>1200000000 or x[1]<1200000000))
        powers.append(x)
    return info,discard,powers


def canonical(case,a,b):
    # Rotate the digits so the deficient color comes first.
    if cases[case][0]==20:
        a,b=F.J^a^b,a
    need(a.bit_count()==19 and b.bit_count()==20 and not a&b)
    return a,b


def controls(bins):
    for case in range(len(cases)):
        w,i,j,g=select(case)
        for h,r in CUTS:
            info,discard,hits=parse(run(bins[w],case,h,r,h),case,h,r,h)
            visits=checks=balanced=0
            for last in combinations(range(h,59),w-h):
                bits=tuple(range(h))+last
                if any(59*k<=w*t for k,t in enumerate(bits) if k or t):
                    continue
                visits+=1
                a=sum(1<<x for x in bits)
                b=0
                for x in bits:
                    b^=((g<<x)&F.J)^(g>>(59-x))
                checks+=not a&b
                balanced+=not a&b and b.bit_count()==20
            need(info[7]==visits and info[9:11]==[checks,balanced])
    print("head controls passed")


def collect(end,bins,work,ref,certdir):
    need(0<end<=len(cases))
    saved={rec["n"]:rec for rec in ref["certificates"]} if ref else {}
    certs={}
    under=[]
    reports=[]
    blocks=[]
    for mode in range(end):
        w,i,j,g=select(mode)
        expected=None
        for h,r in CUTS:
            full=checks=hash_sum=balanced=0
            hist=[0]*59
            rows=[]
            for m in base["plan"](h,r):
                path=work/f"{mode:03d}-{h}-{r}-{m:02d}.txt" if work else None
                if bins:
                    raw=run(bins[w],mode,h,r,m)
                    if path:
                        if path.exists():
                            need(raw==path.read_bytes())
                        else:
                            part=path.with_suffix(".part")
                            part.write_bytes(raw)
                            part.replace(path)
                elif path:
                    raw=path.read_bytes()
                else:
                    raw=ref["blocks"][len(blocks)].encode("ascii")
                info,discard,peaks=parse(raw,mode,h,r,m)
                full+=info[7]
                checks+=info[9]
                balanced+=info[10]
                hash_sum=(hash_sum+info[11])%(1<<64)
                hist=[x+y for x,y in zip(hist,discard)]
                rows.extend(peaks)
                blocks.append(raw.decode("ascii"))
            need(full==comb(59,w)//59 and sum(hist)+len(rows)==balanced)
            current=(checks,balanced,hash_sum,hist,sorted(rows))
            if expected is None:
                expected=current
            else:
                need(current==expected)
        count=0
        for row in sorted(rows):
            lo,hi,k,a,b=row
            if lo>1200000000:
                continue
            a,b=canonical(mode,a,b)
            n,real=base["complement_norm"](a,b)
            if n not in saved and certdir:
                saved[n]=json.loads((certdir/(str(n)+".json")).read_text())
            need(n in saved and saved[n]["n"]==n)
            certs[n]=saved[n]
            need(base["exclusion"](mode,a,b,certs)==n)
            under.append([mode,*row,n])
            count+=1
        reports.append([*cases[mode],checks,balanced,len(rows),count])
    return dict(blocks=blocks,summary=reports,exclusions=under,
                certificates=[certs[n] for n in sorted(certs)])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--end",type=int)
    ap.add_argument("--binary",nargs=2,type=Path,metavar=("A19","A20"))
    ap.add_argument("--work",type=Path)
    ap.add_argument("--certificates",type=Path)
    ap.add_argument("--compare",type=Path)
    ap.add_argument("--write",type=Path)
    ap.add_argument("--controls",action="store_true")
    opts=ap.parse_args()
    bins={19:opts.binary[0],20:opts.binary[1]} if opts.binary else None
    if opts.controls:
        need(opts.binary)
        controls(bins)
    if opts.compare or opts.write or not opts.controls:
        ref=json.loads(gzip.decompress(opts.compare.read_bytes())) if opts.compare else None
        end=opts.end or (len(ref["summary"]) if ref else len(cases))
        if opts.work:
            opts.work.mkdir(exist_ok=True,parents=True)
        need(ref or opts.work or opts.binary)
        data=collect(end,bins,opts.work,ref,opts.certificates)
        if ref:
            need(ref==data)
        if opts.write:
            payload=(json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode("ascii")
            opts.write.write_bytes(gzip.compress(payload,mtime=0))
        print("coverage",end,len(cases),"blocks",len(data["blocks"]))
        for i,j in ((0,4),(4,8)):
            part=data["summary"][i:j]
            if part:
                print(i,len(part),[sum(row[c] for row in part) for c in range(4,8)])
