"""Test eight switches after aligning a whole color at 53 or 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import gzip
import json
import os
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
REF=runpy.run_path(str(HERE/"common-color-six.py"))
need,bits,mask,digest,store,encode=(REF[k] for k in
                                   ("need","bits","mask","digest","store","encode"))
STEP=256


def supports(p):
    # Center, then represent nonzero sites by exponents of 2 up to rotation.
    n=p-1
    powers=[pow(2,j,p) for j in range(n)]
    index={a:j for j,a in enumerate(powers)}
    need(len(index)==n,"primitive root")
    pick=[]
    for k in (7,8):
        # Rotate the exponents to the least integer mask. Its wrap gap is maximal.
        limit=n-(n+k-1)//k
        for mid in combinations(powers[1:limit],k-2):
            last=(-1-sum(mid))%p
            if not last or not index[mid[-1]]<index[last]<=limit:
                continue
            values=(1,*mid,last)
            x=mask(index[i] for i in values)
            if any(((x>>j)|((x&((1<<j)-1))<<(n-j)))<=x
                   for j in (index[i] for i in values[1:])):
                continue
            pick.append(mask(values)|int(k==7))
    expected=comb(p,8)//p-comb(n//2,4)
    need(len(set(pick))==len(pick) and len(pick)*n==expected,"support count")
    return sorted(pick)


def space(p,b):
    # The zero constraints on B use only the distances within B.
    sites=bits(b)
    distances=[0]+[1<<min(i,p-i) for i in range(1,p)]
    pivots={}
    feasible=True
    for i in sites:
        v=1
        for j in sites:
            v^=distances[i-j]
        while v>1:
            k=v.bit_length()
            if k not in pivots:
                pivots[k]=v
                break
            v^=pivots[k]
        if v==1:
            feasible=False
    return p//2-len(pivots),feasible


def counts(p,support,size,dim,feasible,line):
    key,*v=line.split()
    period,b,e,d,n,w,a,s,l,c,z,pairs=map(int,v)
    need(key=="done" and (period,b,e,d)==(p,support,size,dim),"row key")
    need(n==(1<<dim if feasible or e%2==0 else 0),"dimension")
    need(n>=w>=0 and 35*w>=a>=s>=0 and l>=s and bool(l)==bool(s)
         and l>=c>=z==pairs==0,"counts or pair")
    need(line=="done "+" ".join(v)+"\n","format")
    return [n,w,a,s,l,c,z,pairs]


def execute(exe,p,keys,work,direct=False):
    need(not (work/"witness.txt").exists(),"pending witness")
    cmd=[exe,str(-p if direct else p),*map(str,keys)]
    out=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,close_fds=False)
    if p>=53 and "pair " in out.stdout:
        store(work/"witness.txt",out.stdout)
        raise ArithmeticError("physical witness")
    out.check_returncode()
    return out.stdout


def controls(exe,p,keys,work):
    # Directly test each of 35 sign assignments for small and target controls.
    for q,sample in ((11,[255,383,495]),(29,[255,383,495,9019,23085]),
                     (p,keys[:4]+keys[-4:])):
        need(all(x.bit_count()==8 for x in sample),"control weight")
        a=execute(exe,q,sample,work)
        b=execute(exe,q,sample,work,True)
        need(sorted(a.splitlines())==sorted(b.splitlines()),"direct comparison")
        print("direct check",q,len(sample),flush=True)
    # Reproduce every nonzero switch filter in the prior six-site calculation.
    prev=json.loads(gzip.decompress((HERE/f"common-color-six-{p}.json.gz").read_bytes()))
    subset=sorted({r[0] for r in prev["rows"] if r[12]}|{r[0] for r in prev["rows"][:128]})
    index={r[0]:{} for r in prev["rows"]}
    for r in prev["rows"]:
        index[r[0]][r[1]]=[*r[2:5],r[12],*r[14:]]
    stream=sha256()
    for start in range(0,len(subset),32):
        batch=subset[start:start+32]
        path=work/f"six-{p}-{start:04d}.txt"
        raw=path.read_text() if path.exists() else execute(exe,p,batch,work)
        lines=raw.splitlines()
        need(len(lines)==2*len(batch),"control length")
        for i,line in enumerate(lines):
            key,*words=line.split()
            q,b,size,*row=map(int,words)
            need(key=="done" and (p,batch[i//2],(p+1)//3-1+i%2)==(q,b,size)
                 and row==index[b][size],"six-site replay")
        stream.update(raw.encode())
        if not path.exists():
            store(path,raw)
    print("six-site check",p,len(subset),stream.hexdigest(),flush=True)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("period",type=int,choices=(53,59))
    ap.add_argument("--work",type=Path)
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--controls",action="store_true")
    out=ap.add_mutually_exclusive_group(required=True)
    out.add_argument("--write",type=Path)
    out.add_argument("--compare",type=Path)
    a=ap.parse_args()
    p,work=a.period,a.work
    exe=a.binary.resolve() if a.binary else None
    need((not exe or work) and (not a.controls or exe) and (work or a.compare),"options")
    saved=json.loads(gzip.decompress(a.compare.read_bytes())) if a.compare else None
    names=("common-switch-eight.cpp","common-switch-eight.py","common-color-six.py",
           "common-color-five.py",f"common-color-six-{p}.json.gz")
    pins={f:digest(HERE/f) for f in names}
    if work:
        work.mkdir(exist_ok=True,parents=True)
        guard=(work/"queue.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        plan=work/f"plan-{p}.json"
        need(not (work/"witness.txt").exists(),"pending witness")
        if exe:
            store(plan,encode(dict(binary=digest(exe),sources=pins)))
        need(json.loads(plan.read_bytes())["sources"]==pins,"source pins")
    keys=supports(p)
    print("supports",p,len(keys),flush=True)
    if a.controls:
        controls(exe,p,keys,work)
    sizes=[17] if p==53 else [19,20]
    rows=[]
    stream=sha256()
    for start in range(0,len(keys),STEP):
        batch=keys[start:start+STEP]
        if work:
            need(not (work/"witness.txt").exists(),"pending witness")
            path=work/f"{p}-{start:06d}.txt"
            if path.exists():
                raw=path.read_text()
            else:
                need(exe,"missing batch")
                raw=execute(exe,p,batch,work)
            lines=raw.splitlines(keepends=True)
            need(len(lines)==len(sizes)*len(batch),"batch size")
        for i,b in enumerate(batch):
            dim,ok=space(p,b)
            if i==0:
                need((dim,ok)==REF["space"](p,b)[:2],"literal dimension")
            for j,e in enumerate(sizes):
                if work:
                    line=lines[len(sizes)*i+j]
                else:
                    rec=saved["rows"][len(rows)]
                    line="done "+" ".join(map(str,[p,b,e,dim,*rec]))+"\n"
                row=counts(p,b,e,dim,ok,line)
                stream.update(line.encode())
                rows.append(row)
        if work and not path.exists():
            store(path,raw)
        if start%(STEP*32)==0:
            print("progress",p,start+len(batch),len(keys),flush=True)
    totals=[[sum(v) for v in zip(*rows[j::len(sizes)])] for j in range(len(sizes))]
    result=dict(sources=pins,period=p,supports=len(keys),sizes=sizes,
                sha256=stream.hexdigest(),rows=rows,totals=totals)
    if a.compare:
        need(result==saved,"receipt mismatch")
    else:
        data=encode(result).encode()
        if a.write.exists():
            need(gzip.decompress(a.write.read_bytes())==data,"conflicting results")
        else:
            f=a.write.with_suffix(f".{os.getpid()}.pending")
            f.write_bytes(gzip.compress(data,compresslevel=6,mtime=0))
            f.replace(a.write)
    print("complete",p,len(keys),totals,stream.hexdigest(),flush=True)


if __name__=="__main__":
    main()
