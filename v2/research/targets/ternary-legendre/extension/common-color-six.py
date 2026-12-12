"""Check exactly six switches or six additional agreements outside one shared color."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import json
import os
import runpy
import gzip

HERE=Path(__file__).resolve().parent


def need(ok,msg):
    if not ok:
        raise ValueError(msg)


OLD=runpy.run_path(str(HERE/"common-color-five.py"))
bits,mask,digest,store,encode,execute=[OLD[k] for k in
                                    ("bits","mask","digest","store","encode","execute")]

def plans(p):
    # Each ordered pair of distinct sites has a unique image (0,1).
    done=set()
    rows=[]
    for quad in combinations(range(2,p),4):
        sites=(0,1,*quad)
        if sites in done:
            continue
        images=Counter()
        for a in sites:
            for b in sites:
                if a==b:
                    continue
                u=pow(b-a,-1,p)
                images[tuple(sorted((i-a)*u%p for i in sites))]+=1
        need(min(images)==sites and not done.intersection(images),"canonical support")
        done.update(images)
        stabilizer=images[sites]
        need(all(n==stabilizer for n in images.values()),"stabilizer")
        twice=2*sum(sites)*pow(6,-1,p)%p
        reflected=all((twice-i)%p in sites for i in sites)
        need(reflected==(stabilizer%2==0),"reflection")
        rows.append((mask(sites),p*(p-1)//stabilizer,reflected))
    need(len(done)==comb(p-2,4) and sum(n for _,n,_ in rows)==comb(p,6),"coverage")
    return rows



def space(p,b):
    # Eliminate directly on E. The low bit of the right side tracks
    # whether the chosen size is odd.
    full=(1<<p)-1
    pivots={}
    sites=bits(b)
    feasible=True
    for x in [full]+[1<<i for i in sites]+[
            mask((i+j)%p for i in sites)^mask((i-j)%p for i in sites)
            for j in range(1,p//2+1)]:
        rhs=int(x==full)
        while x:
            k=x.bit_length()-1
            if k not in pivots:
                pivots[k]=(x,rhs)
                break
            a,c=pivots[k]
            x^=a
            rhs^=c
        if not x and rhs:
            feasible=False
    return p-len(pivots),feasible,pivots


def small_masks(p,b,size):
    if p==11:
        for n in range(size%2,p-5,2):
            for sites in combinations(bits(((1<<p)-1)^b),n):
                yield mask(sites)
        return
    dim,feasible,pivots=space(p,b)
    if not feasible and size%2:
        return
    free=[i for i in range(p) if i not in pivots]
    for j in range(1<<dim):
        e=mask(free[i] for i in bits(j))
        for k in sorted(pivots):
            x,r=pivots[k]
            if ((x&e).bit_count()+r*size)%2:
                e|=1<<k
        yield e


CONTROL=[287,4127,4194447]

def direct(b,p,size):
    # All E by direct subsets at 11 and by the defining equations at 29.
    h=(p+1)//3
    full=(1<<p)-1
    def signed(s,f=0):
        return [(1 if s>>i&1 else 0)*(-1 if f>>i&1 else 1) for i in range(p)]
    def dot(v,w):
        return [sum(v[i]*w[(i+j)%p] for i in range(p)) for j in range(p)]
    def skew(v,w):
        a=dot(v,w)
        return [a[j]-a[-j] for j in range(p)]
    def norm(v):
        return dot(v,v)
    rows=[[0]*7 for _ in (0,1)]
    hits=set()
    total=weighted=0
    for e in small_masks(p,b,size):
        E=signed(e)
        if any(t%2 for t in skew(E,signed(b))):
            continue
        total+=1
        if e.bit_count()!=size:
            continue
        weighted+=1
        large=full^b^e
        parity=dot(E,signed(large))
        for which in combinations(bits(b)[1:],3):
            m=mask(which)
            B=signed(b,m)
            delta=skew(E,B)
            for mode,r in enumerate(rows):
                if any((x-2*mode*y)%4 for x,y in zip(delta,parity)):
                    continue
                r[0]+=1
                if not mode and any(delta):
                    continue
                r[1]+=1
                count=0
                large_sites=bits(large)
                width=len(large_sites)
                weight=width//2
                for j in range(1<<width):
                    if (width%2==0 and j&1) or j.bit_count()%2!=weight%2:
                        continue
                    q=mask(large_sites[k] for k in bits(j))
                    L=signed(large,q)
                    skew_large=skew(E,L)
                    test=[3*a+d+c-(2*size-h-1) for a,d,c in zip(norm(E),norm(B),norm(L))][1:]
                    if any(v%4 for v in test) or (mode and any(v%4 for v in skew_large)):
                        continue
                    count+=1
                    r[3]+=1
                    if q.bit_count()!=weight:
                        continue
                    r[4]+=1
                    if any(test) or (mode and any(skew_large)):
                        continue
                    r[5]+=1
                    a=(b^m)|(large^q)
                    c=(m|(large^q)) if mode else ((b^m)|q)
                    words=[[0 if e>>i&1 else 1 if f>>i&1 else 2 for i in range(p)] for f in (a,c)]
                    for s in range(1,p):
                        t=Counter((x[(i+s)%p]-x[i])%3 for x in words for i in range(p))
                        need([t[i] for i in range(3)]==[2*h-2,2*h,2*h],"lag test")
                    r[6]+=1
                    hits.add((mode,e,a,c))
                r[2]+=bool(count)
    return [total,weighted,*rows[0],*rows[1]],hits



def controls(exe):
    for p,keys in [(11,[b for b,_,_ in plans(11)]),(29,CONTROL)]:
        h=(p+1)//3
        total=Counter()
        for b in keys:
            lines=execute(exe,p,[b]).splitlines()
            reports=[list(map(int,line.split()[1:])) for line in lines if line.startswith("done ")]
            witnesses={tuple(map(int,line.split()[1:])) for line in lines if line.startswith("pair ")}
            dim,feasible,_=space(p,b)
            want=[]
            hits=set()
            for size in (h-1,h):
                counts,words=direct(b,p,size)
                need(counts[0]==(1<<dim if feasible or not size%2 else 0),"direct dimension")
                want.append([p,b,size,dim,*counts])
                hits.update(words)
                total.update(dict(enumerate(counts)))
            need(reports==want and hits==witnesses and len(lines)==2+len(hits),"direct control")
        print("controls",p,len(keys),[total[j] for j in range(16)],flush=True)


def render(p,row):
    return "done "+" ".join(map(str,[p,*row]))+"\n"


def parse(p,b,size,dim,feasible,line):
    key,*v=line.split()
    period,support,e,d,n,w,*c=map(int,v)
    total=1<<dim if feasible or size%2==0 else 0
    need(key=="done" and (period,support,e)==(p,b,size) and
         d==dim and n==total and 0<=w<=n and len(c)==14,"support space")
    for j in (0,7):
        a,t,r,q,u,v,h=c[j:j+7]
        need(10*w>=a>=t>=r>=0 and q>=r and q>=u>=v==h==0,"counters or pair")
        need((j==0 or a==t) and bool(r)==bool(q),"system control")
    if size==18:
        need(c[7]==0,"shared majority congruence")
    if c[1]:
        places=bits(b)
        need(any((sum(places)-2*sum(t))%p==0 for t in combinations(places[1:],3)),
             "common agreement moment")
    row=[b,size,d,n,w,*c]
    need(line==render(p,row),"record format")
    return row


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("period",type=int,choices=(53,59))
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--work",type=Path)
    ap.add_argument("--controls",action="store_true")
    output=ap.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    a=ap.parse_args()
    p,work=a.period,a.work
    h=(p+1)//3
    exe=a.binary.resolve() if a.binary else None
    need((not exe or work) and (not a.controls or exe) and (work or a.compare),"options")
    pins={f:digest(HERE/f) for f in ("common-color-six.cpp","common-color-six.py","common-color-five.py")}
    saved=json.loads(gzip.decompress(a.compare.read_bytes())) if a.compare else None
    if work:
        work.mkdir(exist_ok=True,parents=True)
        guard=(work/"queue.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        plan=work/"plan.json"
        need(not (work/"witness.txt").exists(),"pending witness")
        if exe:
            store(plan,encode(dict(binary=digest(exe),sources=pins)))
        need(json.loads(plan.read_bytes())["sources"]==pins,"source pins")
    if a.controls:
        controls(exe)
    records=plans(p)
    keep=[b for b,n,r in records if not r]
    omit=[[b,n] for b,n,r in records if r]
    need(all(n==p*(p-1) for b,n,r in records if not r),"free supports")
    print("classes",p,len(records),len(omit),len(keep),flush=True)
    rows=[]
    stream=sha256()
    for start in range(0,len(keep),16):
        keys=keep[start:start+16]
        if work:
            need(not (work/"witness.txt").exists(),"pending witness")
            path=work/f"{p}-{start:05d}.txt"
            if path.exists():
                raw=path.read_text()
            else:
                need(exe,"missing batch")
                raw=execute(exe,p,keys,work)
        else:
            raw="".join(render(p,r) for r in saved["rows"][2*start:2*start+32])
        lines=raw.splitlines(keepends=True)
        need(len(lines)==2*len(keys),"batch coverage")
        for i,b in enumerate(keys):
            dim,feasible,_=space(p,b)
            for j,size in enumerate((h-1,h)):
                rows.append(parse(p,b,size,dim,feasible,lines[2*i+j]))
        stream.update(raw.encode())
        if work and not path.exists():
            store(path,raw)
        if start%320==0:
            print("progress",p,len(rows)//2,len(keep),flush=True)
    totals=[[sum(v) for v in zip(*(r[3:] for r in rows[j::2]))] for j in (0,1)]
    result=dict(period=p,sources=pins,reflections=omit,rows=rows,
                totals=totals,sha256=stream.hexdigest())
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
    print("complete",p,len(rows)//2,totals,flush=True)


if __name__=="__main__":
    main()
