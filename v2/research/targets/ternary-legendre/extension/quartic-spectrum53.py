"""Check exceptional all-odd period-53 spectra, using binary mask arithmetic."""
import argparse
import gzip
import hashlib
import json
from math import gcd, isqrt
from pathlib import Path
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
Field=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"]
psd=runpy.run_path(str(HERE/"even-windings53.py"))["psd"]
k=Field(53)
J=k.J
L=(1<<26)-1
Q=1266205
R=1115565495788559
rho=R^k.mul(R,R)
g=2^k.star(2)
v=k.power(11,((1<<52)-1)//Q)


def need(condition):
    if not condition:
        raise ArithmeticError("exceptional spectrum")


def lift(x,parity=1):
    return x if x.bit_count()%2==parity else x^J


def canon(x):
    return x^J if x>>52 else x


def log_table(gen,order):
    n=isqrt(order)+1
    baby={}
    a=1
    for i in range(n):
        baby[a]=i
        a=k.mul(a,gen)
    step=k.div(1,a)
    def log(z):
        value=z
        for i in range(n):
            if value in baby:
                j=(n*i+baby[value])%order
                need(k.power(gen,j)==z)
                return j
            value=k.mul(step,value)
        raise ArithmeticError("logarithm")
    return log


def normalize(masks):
    real=log_table(g,L)
    unit=log_table(v,Q)
    for A,B in masks:
        need(not A&B and A.bit_count()==17 and B.bit_count()==18)
        x,y=map(canon,(A,B))
        for _ in range(4):
            r=k.norm(x)^k.norm(y)^k.mul(k.star(x),y)
            if r==R:
                break
            x,y=k.mul(x,x),k.mul(y,y)
        need(k.data((x,y,x^y))[1]==R)
        def component(x,y):
            t=k.mul(rho,x)^y
            return t,k.power(k.norm(t),1<<25)
        i=real(k.mul(rho,component(x,y)[1]))
        orbit=[]
        for _ in range(26):
            orbit.append((i,x,y))
            x,y=k.power(x,4),k.power(x^y,4)
            i=-4*i%L
        i,x,y=min(orbit)
        t,a=component(x,y)
        need(a==k.mul(rho^1,k.power(g,i)))
        u=k.div(t,a)
        need(k.norm(u)==1)
        w=k.power(u,Q)
        shift=next(1<<d for d in range(53) if k.mul(w,k.power(2,d*Q))==1)
        j=unit(k.mul(u,shift))
        yield i,j,lift(k.mul(x,shift)),lift(k.mul(y,shift),0)

MASKS=[
    (164928229633248,5673815014216454),
    (1196699157033608,7084817028087845),
    (4698144825450496,2547620123858836),
    (256204798523672,8447417026510884),
    (2313404696404005,6339097027758466),
    (1293956206723201,351866658564380),
    (6757117515105228,2181600490039313),
    (49505210992275,5086995963975720),
    (5639844772463409,939009928626308),
    (2364010697659520,2130581073218076),
    (4629642498687024,2823842651254660),
    (285612126241123,4745647249434776),
    (8217065976643648,670104628107),
    (4811008545381,4998437985258514),
]
PLAN_HASH="cfdd53a06dd2320aa056462539b07b8b686fa1b1d55f5314d4c3caaf45a8c7a5"
BATCH=2048
TOTAL=645256


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def verify_constants():
    need(k.power(R,4)^R==1 and k.star(R)==1^R)
    need(k.power(rho,2)==1^rho and k.star(rho)==rho)
    need(k.norm(R^rho^1)==rho^1 and k.star(g)==g)
    need(k.power(g,L)==1 and all(k.power(g,L//p)!=1 for p in (3,2731,8191)))
    need(gcd(Q,53)==1 and Q*53==L+2 and k.power(v,Q)==1)
    need(all(k.power(v,Q//p)!=1 for p in (5,157,1613)))
    need(tuple(map(lift,(g,k.div(1,g),v,rho,rho^1,k.mul(rho,R^rho^1))))==(
        4503599627370493,5404319552844595,8674906003128103,3697175711994157,
        5310023542746835,8211083831434236))


def getplan(raw):
    need(digest(raw)==PLAN_HASH)
    plan=list(map(int,raw.splitlines()))
    need(len(plan)==TOTAL and all(a<b for a,b in zip(plan,plan[1:])))
    return plan


def execute(binary,indices,mode="--scan"):
    data="".join(f"{x}\n" for x in indices).encode()
    return subprocess.check_output([str(binary),mode],input=data)


def controls(binary):
    verify_constants()
    raw=subprocess.check_output([str(binary),"--plan"])
    plan=getplan(raw)
    need(subprocess.check_output([str(binary),"--direct"])==raw)
    expected=set(normalize(MASKS))
    need(len(expected)==len(MASKS))
    indices=sorted({i for i,j,a,b in expected}|set(plan[:3]+plan[-3:]+plan[::100000]))
    need(set(indices)<=set(plan))
    fast=execute(binary,indices)
    need(fast==execute(binary,indices,"--plain"))
    got={tuple(map(int,line.split()[1:])) for line in fast.splitlines() if line.startswith(b"H ")}
    need(expected<=got)
    need(all(not psd(a,b) for i,j,a,b in expected))
    print("checked plans and",len(indices),"indices,",len(expected),"positive controls,",
          len(got),"hits",digest(fast),flush=True)


def pow_table(base,stride):
    def seq(x):
        z=1
        row=[]
        for _ in range(stride):
            row.append(z)
            z=k.mul(z,x)
        return row
    low=seq(base)
    high=seq(k.power(base,stride))
    def value(i):
        return k.mul(high[i//stride],low[i%stride])
    return value


def collect(plan,work,binary,end):
    need(0<end<=len(plan) and (end==len(plan) or end%BATCH==0))
    blocks=[]
    for start in range(0,end,BATCH):
        indices=plan[start:start+BATCH]
        name=work/f"block-{start:06}.txt" if work else None
        if binary:
            raw=execute(binary,indices)
            if name:
                if name.exists():
                    need(name.read_bytes()==raw)
                else:
                    temp=name.with_suffix(".tmp")
                    temp.write_bytes(raw)
                    temp.replace(name)
        else:
            raw=name.read_bytes()
        weight=done=n=0
        hits=[]
        jprev=-1
        for line in raw.splitlines():
            kind,idx,x,y,z=line.split()
            i,j,a,b=map(int,(idx,x,y,z))
            need(i==indices[done])
            if kind==b"H":
                need(jprev<j<Q)
                if psd(a,b):
                    raise ArithmeticError(f"review PSD survivor {i} {j} {a} {b}")
                hits.append([i,j,a,b])
                n+=1
                jprev=j
            else:
                need(kind==b"S" and j==Q and b==n and 0<=b<=a<=Q)
                weight+=a
                done+=1
                n=0
                jprev=-1
        need(done==len(indices) and n==0)
        blocks.append([start,done,indices[0],indices[-1],weight,digest(raw),hits])
    return {"plan":PLAN_HASH,"end":end,"blocks":blocks}


def audit(data,plan=None):
    verify_constants()
    end=data["end"]
    need(data["plan"]==PLAN_HASH and 0<end<=TOTAL and (end==TOTAL or end%BATCH==0))
    need(len(data["blocks"])==(end+BATCH-1)//BATCH)
    gp=pow_table(g,8192)
    vp=pow_table(v,1152)
    ef=runpy.run_path(str(HERE/"even-windings53.py"))
    bits=40
    scale=1<<bits
    roots=ef["root_table"](bits)
    waves=[[[roots[(3*j*s+53*c)%159] for c in range(3)] for j in range(53)]
           for s in range(1,53)]
    # The distance between true and rounded transform is below 38 grid units.
    # Keep searching a word until it cannot lower the smallest known peak.
    record=None
    min_lower=54*scale
    def check_peak(a,b,ij):
        nonlocal record,min_lower
        word=ef["digits"](a,b)
        peak=0
        for s,table in enumerate(waves,1):
            x=y=0
            for row,color in zip(table,word):
                dx,dy=row[color]
                x+=dx
                y+=dy
            norm=x*x+y*y
            if norm>peak:
                peak=norm
                lag=s
                if record and norm>(record[0]+38)**2:
                    return
        lo=isqrt(peak)-38
        hi=lo+77
        need(lo**2>108*scale**2 and lo>0)
        min_lower=min(min_lower,lo)
        if not record or hi<record[0]:
            record=(hi,*ij,a,b,lag)
    controls_seen=set()
    controls_wanted=set(normalize(MASKS))
    whits=count=0
    last=-1
    for ib,(start,n,first,final,weight,sha,hits) in enumerate(data["blocks"]):
        need(start==ib*BATCH and n==min(BATCH,end-start))
        need(last<first<=final<L and len(sha)==64 and len(hits)<=weight<=n*Q)
        if plan:
            need((first,final)==(plan[start],plan[start+n-1]))
            index=set(plan[start:start+n])
        last=final
        whits+=weight
        previous=(-1,-1)
        for i,j,A,B in hits:
            need(previous<(i,j) and first<=i<=final and 0<=j<Q and (not plan or i in index))
            previous=i,j
            a=k.mul(rho^1,gp(i))
            b=k.mul(k.mul(rho,R^rho^1),gp(L-i))
            u=vp(j)
            need(A==lift(k.mul(a^b,u)))
            need(B==lift(k.mul(k.mul(rho^1,a)^k.mul(rho,b),u),0))
            check_peak(A,B,(i,j))
            count+=1
            if (i,j,A,B) in controls_wanted:
                controls_seen.add((i,j,A,B))
    need(controls_seen=={row for row in controls_wanted if row[0]<=last})
    summary=dict(indices=end,phases=end*Q,weight=whits,balanced=count,psd=0)
    if record:
        # A reproducible bracket in billionths of one unit of power.
        summary.update(best=list(record[1:]),min_peak=[
            min_lower**2*10**9//scale**2,record[0]**2*10**9//scale**2+1])
    return summary

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--binary",type=Path,help="run the scanner and compare any existing raw blocks")
    ap.add_argument("--controls",action="store_true")
    ap.add_argument("--work",type=Path,help="raw checkpoint directory")
    ap.add_argument("--plan",type=Path,help="saved list of indices")
    ap.add_argument("--end",type=int,default=TOTAL)
    ap.add_argument("--compare",type=Path)
    ap.add_argument("--write",type=Path)
    opts=ap.parse_args()
    binary=opts.binary.resolve() if opts.binary else None
    if opts.controls:
        need(binary is not None)
        controls(binary)
        if not (opts.compare or opts.write or opts.work):
            return
    ref=json.loads(gzip.decompress(opts.compare.read_bytes())) if opts.compare else None
    plan=getplan(opts.plan.read_bytes()) if opts.plan else None
    if binary:
        plan=getplan(subprocess.check_output([str(binary),"--plan"]))
    if opts.work or binary:
        need(plan is not None)
        if opts.work:
            opts.work.mkdir(exist_ok=True,parents=True)
        data=collect(plan,opts.work,binary,opts.end)
    else:
        need(ref is not None and ref["end"]==opts.end)
        data=ref.copy()
    data["summary"]=audit(data,plan)
    if ref:
        need(ref==data)
    if opts.write:
        raw=json.dumps(data,sort_keys=True,separators=(",",":")).encode()
        opts.write.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
    print(json.dumps(data["summary"],sort_keys=True))


if __name__=="__main__":
    main()
