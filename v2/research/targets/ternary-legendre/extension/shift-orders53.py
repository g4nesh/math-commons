"""Orders 157, 785 and 1613 modulo phase and shift in the period-53 primitive conjugate test."""
from pathlib import Path
import argparse
import gzip
import json
import runpy
import subprocess
from math import comb, gcd

HERE=Path(__file__).resolve().parent
base=runpy.run_path(str(HERE/"shift-ratio.py"))
need=base["need"]
Field=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"]
K=Field(53)
rho=3697175711994157


def alphabet():
    # 0,1,rho,rho^2 in binary coordinates. Addition is XOR.
    bar=(0,1,3,2)
    def mul(a,b):
        return 0 if not a*b else 1+(a+b-2)%3
    for lam in (1,2,3):
        values=[bar[x]^mul(lam,x) for x in range(4)]
        need({x for x,z in enumerate(values) if not z}=={0,lam})
        need(len(set(values))==2)
    for m in range(1,16):
        support={x for x in range(4) if m>>x&1}
        match=any(len({bar[x]^mul(lam,x) for x in support})==1 for lam in (1,2,3))
        need(match==(len(support)<=2))
    for p,limit,out in ((53,8065,[1,5,53,157,265,785,1613,2731]),(59,233,[1,59])):
        n=((1<<(p-1))-1)//3
        need([d for d in range(1,limit) if n%d==0]==out)
    need([d for d in range(1,785) if ((1<<52)-1)//159%d==0]==[1,5,157])


alphabet()


def catalogue():
    for d,s in ((157,0),(785,0),(157,1),(1613,0)):
        gen=K.power(11,((1<<52)-1)//d)
        need(K.power(gen,d)==1 and gen!=1)
        if d==785:
            need(K.power(gen,d//5)!=1 and K.power(gen,d//157)!=1)
        units={j for j in range(1,d) if gcd(j,d)==1}
        indices=[]
        while units:
            j=min(units)
            orb={j} if s else {j*pow(2,i,d)%d for i in range(52)}
            need(len(orb)==(1 if s else 52) and orb<=units)
            indices.append(j)
            units-=orb
        need(len(indices)==(156 if s else {157:3,785:12,1613:31}[d]))
        for j in indices:
            t=K.mul(1<<s,K.power(gen,j))
            z=rho^K.div(1,1^t)
            e=z if z.bit_count()%2==0 else z^((1<<53)-1)
            need(e.bit_count()==26 and e%2==0)
            need(K.norm(t)==1 and K.star(z)==z^1 and K.mul(e,1)==z)
            yield d,s,j,e


cases=list(catalogue())
need(len(set(x for _,_,_,x in cases))==len(cases)==202)
base["configure"](53,(e for _,_,_,e in cases))
CUTS=((16,22),(17,22))


def run(binary,mode,h,r,m,fds=()):
    n,_=base["plan"](h,r)[m]
    data=(str(cases[mode][3])+"\n").encode()+base["grid"]()
    return subprocess.check_output([str(binary.resolve()),*map(str,[mode,h,r,m,0,n])],
                                   input=data,pass_fds=fds)


def parse(raw,mode,h,r,m):
    info,discard,hits=base["parse"](raw,mode,h,r,m)
    peaks=[]
    for a,b in hits:
        x=base["peak"](mode,a,b)
        need(x[1]<1200000000)
        need(x[0]>1080000000 or x[1]<1080000000)
        peaks.append(x)
    return info,discard,peaks


def controls(binary):
    from itertools import combinations
    for i in (0,1,2,3,14,15,170,171,201):
        for h,r in CUTS:
            for m in (16,17):
                if m not in base["plan"](h,r):
                    continue
                info,_,_=parse(run(binary,i,h,r,m),i,h,r,m)
                def good(a):
                    return all(53*i>17*j for i,j in enumerate(a) if i or j)
                count=sum(good(u+v) for u in combinations(range(h),m)
                          for v in combinations(range(h,53),17-m))
                need(info[7]==count)
    for i,a,b in ((0,22064937701557,6052324351001160),
                  (170,4522688187541,1874396516057418)):
        _,_,peaks=parse(run(binary,i,16,22,6),i,16,22,6)
        need(any(u[3:]==[a,b] for u in peaks))
    print("endpoint and hit controls verified")


def collect(end,binary,work,ref,certdir):
    need(0<end<=len(cases))
    saved={rec["n"]:rec for rec in ref["certificates"]} if ref else {}
    certs={}
    under=[]
    reports=[]
    blocks=[]
    for mode in range(end):
        expected=None
        for h,r in CUTS:
            full=checks=hash_sum=balanced=0
            hist=[0]*53
            rows=[]
            for m in base["plan"](h,r):
                path=work/f"{mode:03d}-{h}-{r}-{m:02d}.txt" if work else None
                if binary:
                    raw=run(binary,mode,h,r,m)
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
            need(full==comb(53,17)//53 and sum(hist)+len(rows)==balanced)
            current=(checks,balanced,hash_sum,hist,sorted(rows))
            if expected is None:
                expected=current
            else:
                need(current==expected)
        count=0
        for row in sorted(rows):
            lo,hi,k,a,b=row
            if lo>1080000000:
                continue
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
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--work",type=Path)
    ap.add_argument("--certificates",type=Path)
    ap.add_argument("--compare",type=Path)
    ap.add_argument("--write",type=Path)
    ap.add_argument("--controls",action="store_true")
    opts=ap.parse_args()
    if opts.controls:
        need(opts.binary)
        controls(opts.binary)
    if opts.compare or opts.write or not opts.controls:
        ref=json.loads(gzip.decompress(opts.compare.read_bytes())) if opts.compare else None
        end=opts.end or (len(ref["summary"]) if ref else len(cases))
        if opts.work:
            opts.work.mkdir(exist_ok=True,parents=True)
        need(ref or opts.work or opts.binary)
        data=collect(end,opts.binary,opts.work,ref,opts.certificates)
        if ref:
            need(ref==data)
        if opts.write:
            payload=(json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode("ascii")
            opts.write.write_bytes(gzip.compress(payload,mtime=0))
        print("coverage",end,len(cases),"blocks",len(data["blocks"]))
        for i,j in ((0,3),(3,15),(15,171),(171,202)):
            part=data["summary"][i:j]
            if part:
                print(i,len(part),[sum(row[c] for row in part) for c in range(4,8)])
