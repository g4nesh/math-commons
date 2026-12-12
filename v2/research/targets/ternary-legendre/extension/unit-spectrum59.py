"""Period-59 balanced words with identity autocorrelation modulo two."""
import argparse
import gzip
import hashlib
import json
from math import gcd
from pathlib import Path
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
Field=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"]
spec=runpy.run_path(str(HERE/"one-split-spectrum.py"))
k=Field(59)
J=k.J
M=(1<<29)+1
L=M//3
Q=M//59
SIZE=(Q+1)//2
CENTER=-3*pow(118,-1,Q)%Q
base=k.power(11,(1<<29)-1)
g=k.power(base,3)
v=k.power(base,59)
rho=k.power(base,L)
BATCH=1024
PLAN_HASH="58e647ca3b635f4ef4e7ca3fc780e513c3e98f013e34645312977e1fb26367ef"
TOTAL=771540


def need(ok):
    if not ok:
        raise ArithmeticError("unit-spectrum59")


def odd(x):
    return x if x.bit_count()%2 else x^J


def verify_constants():
    need(k.power(base,M)==1 and k.norm(base)==1)
    need(all(k.power(base,M//p)!=1 for p in (3,59,3033169)))
    need(k.star(rho)==rho^1 and k.power(rho,2)==rho^1)
    need(gcd(3,L)==gcd(59,Q)==1 and CENTER==5629356)
    need(all(len({pow(2,j,p) for j in range(58)})==58 for p in (59,3033169)))
    need(tuple(map(odd,(g,v,rho,rho^1)))==(
        127310043841608951,263177918849245551,420134283961986372,156326468341437114))


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def getplan(raw):
    need(digest(raw)==PLAN_HASH)
    plan=list(map(int,raw.splitlines()))
    need(len(plan)==TOTAL and all(a<b for a,b in zip(plan,plan[1:])))
    return plan


def execute(binary,indices,mode="--scan"):
    data="".join(f"{x}\n" for x in indices).encode()
    return subprocess.check_output([str(binary),mode],input=data)


def profile(a,b):
    c=J^a^b
    need(not a&b and 0<a<J and 0<b<J and sorted(m.bit_count() for m in (a,b,c))==[19,20,20])
    def shift(x,s):
        return (x>>s)|((x<<(59-s))&J)
    out=[]
    for s in range(1,30):
        u,v,w=shift(a,s),shift(b,s),shift(c,s)
        n=((a&u)|(b&v)|(c&w)).bit_count()
        h=((c&u)|(a&v)|(b&w)).bit_count()
        need(n&h&1 and (2*h+n-59)%3==0)
        out.append((n,h,59-n-h))
    return out


def psd(a,b):
    return spec["physical_verdict"](59,profile(a,b))


def hits(raw):
    return [tuple(map(int,line.split()[1:])) for line in raw.splitlines() if line.startswith(b"H ")]


def controls(binary):
    verify_constants()
    plan=subprocess.check_output([str(binary),"--plan"])
    need(subprocess.check_output([str(binary),"--direct"])==plan)
    plan=getplan(plan)
    reduced=execute(binary,plan[:256])
    expected=hits(reduced)
    need(len(expected)==61 and digest(reduced)=="faab8718e478964bc9f49b6ad9d8b5abd983014661b9be32d49b82b47590ab4c")
    indices=sorted(set(plan[:3]+plan[-2:]+[i for i,j,a,b in expected[:6]]))
    fast=execute(binary,indices)
    need(fast==execute(binary,indices,"--plain"))
    full=hits(execute(binary,indices,"--full"))
    got=set(hits(fast))
    need(len(full)==2*len(got))
    shifted={(i,(j-CENTER*i)%Q,a,b) for i,j,a,b in full}
    need({row for row in shifted if row[1]<SIZE}==got)
    other={(i,Q-j):(a,b) for i,j,a,b in shifted if j>=SIZE}
    def reflect(x,t):
        return sum(1<<((t-s)%59) for s in range(59) if (x>>s)&1)
    for i,j,a,b in got:
        need(j>0)
        c,d=other[i,j]
        need(any((reflect(a,t),reflect(b,t))==(c,d) for t in range(59)))
        need([(m,h,l) for m,l,h in profile(a,b)]==profile(c,d))
        word=[0 if a>>s&1 else 1 if b>>s&1 else 2 for s in range(59)]
        need(spec["directed"](59,word)==profile(a,b))
        need(not psd(a,b))
    print("controls",len(indices),len(full),len(got),digest(fast),flush=True)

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
        verified=hashlib.sha256()
        jprev=-1
        for line in raw.splitlines():
            kind,idx,x,y,z=line.split()
            i,j,a,b=map(int,(idx,x,y,z))
            need(i==indices[done])
            if kind==b"H":
                need(jprev<j<SIZE)
                if psd(a,b):
                    raise ArithmeticError(f"review PSD survivor {i} {j} {a} {b}")
                hits.append([i,j])
                verified.update(line+b"\n")
                n+=1
                jprev=j
            else:
                need(kind==b"S" and j==SIZE and b==n and 0<=b<=a<=SIZE)
                weight+=a
                done+=1
                n=0
                jprev=-1
        need(done==len(indices) and n==0)
        blocks.append([start,done,indices[0],indices[-1],weight,digest(raw),verified.hexdigest(),hits])
    return {"plan":PLAN_HASH,"end":end,"blocks":blocks}


def audit(data,plan=None):
    verify_constants()
    end=data["end"]
    need(data["plan"]==PLAN_HASH and 0<end<=TOTAL and (end==TOTAL or end%BATCH==0))
    need(len(data["blocks"])==(end+BATCH-1)//BATCH)
    gp=pow_table(g,16384)
    vp=pow_table(v,3072)
    cosine=spec["physical_grid"](59)
    scale=spec["SCALE"]
    error=59*58//2
    table=[[cosine[(3*j*s+59*d)%177] for s in range(1,30) for d in range(3)]
           for j in range(1,59)]
    # 2*cos*scale is known within 1 unit per unordered pair of sites.
    best=None
    def powers(a,b,i,j):
        nonlocal best
        nums=[m for row in profile(a,b) for m in row]
        peak=0
        for frequency,wave in enumerate(table,1):
            value=59*scale+sum(n*t for n,t in zip(nums,wave))
            if value>peak:
                peak=value
                lag=frequency
                if best and peak-error>best[0]+error:
                    return
        if peak-error<=120*scale:
            raise ArithmeticError(f"review power interval {i} {j} {a} {b} {peak}")
        if not best or peak<best[0]:
            best=peak,i,j,a,b,lag
    count=fixed=weight=0
    last=-1
    for ib,(start,n,first,final,total,sha,rawhits,rows) in enumerate(data["blocks"]):
        need(start==ib*BATCH and n==min(BATCH,end-start))
        need(last<first<=final<L and len(sha)==64 and len(rows)<=total<=n*SIZE)
        if plan:
            need((first,final)==(plan[start],plan[start+n-1]))
            index=set(plan[start:start+n])
        last=final
        weight+=total
        previous=(-1,-1)
        check=hashlib.sha256()
        for i,j in rows:
            need(previous<(i,j) and first<=i<=final and 0<=j<SIZE and (not plan or i in index))
            previous=i,j
            t=gp(i)
            u=vp((CENTER*i+j)%Q)
            a=k.mul(t^1,u)
            b=u^k.mul(rho,a)
            def decode(z):
                z=odd(z)^J
                need(z.bit_count() in (20,40))
                return z if z.bit_count()==20 else z^J
            A,B=decode(a),decode(b)
            check.update(f"H {i} {j} {A} {B}\n".encode())
            powers(A,B,i,j)
            count+=1
            fixed+=j==0
        need(check.hexdigest()==rawhits)
    summary=dict(indices=end,phases=end*SIZE,weight=weight,balanced=count,fixed=fixed,psd=0)
    if best:
        summary.update(best=list(best[1:]),min_peak=[(best[0]-error)*10**7//scale,
                      (best[0]+error)*10**7//scale+1])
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
