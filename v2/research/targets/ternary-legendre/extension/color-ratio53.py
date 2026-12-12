"""Check the centered quartic-mask join and Fourier ceiling."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import gzip
import json
import runpy
import subprocess

HERE=Path(__file__).resolve().parent


def need(ok,reason):
    if not ok:
        raise ArithmeticError(reason)


def sites(mask):
    while mask:
        yield (mask&-mask).bit_length()-1
        mask&=mask-1


def image(p,a,u):
    return sum(1<<(i*u%p) for i in sites(a))


def target(p,a,h):
    b=0
    for u in sites(h):
        b^=(a<<u)|(a>>(p-u))
    return b&((1<<p)-1)


@cache
def blocks(p,m):
    # Count centered subsets of each marked size by dynamic programming.
    w=(p+1)//3
    by=Counter({(0,0,0):1})
    for j in range(p):
        more=Counter()
        for (k,t,r),n in by.items():
            if k<w:
                more[k+1,t+(m>>j&1),(r+j)%p]+=n
        by.update(more)
    l=m.bit_count()
    v=[by[w,i,0] for i in range(l+1)]
    need(p*sum(v)==comb(p,w),"centering")
    need(all(n%l==0 for n in v[1:-1]),"free marked orbits")
    return [v[0]]+[n//l for n in v[1:-1]]+[v[-1]]


@cache
def dilations(p,h):
    # Lookup tables for seven bytes per mask at the target period.
    return [[[image(p,x<<j,u) for x in range(256)] for j in range(0,p,8)]
            for u in sites(h)]


def orbit(tables,a):
    chunks=list(a.to_bytes(len(tables[0]),'little'))
    return [sum(t[x] for t,x in zip(tab,chunks)) for tab in tables]


def parse(raw,p,second):
    w=(p+1)//3
    h=sum(1<<j for j in {pow(t,4,p) for t in range(1,p)})
    m=image(p,h,second+1)
    l=m.bit_count()
    need(l in (5,7,13),"fourth powers")
    tables=dilations(p,h)
    seen=set()
    canonical=Counter()
    by=Counter()
    groups=[]
    for line in raw.splitlines()[:-1]:
        tag,*v=line.split()
        if tag=="block":
            groups.append(list(map(int,v)))
            continue
        a,b=map(int,v)
        need(tag=="row" and not groups and 0<a<1<<p and a not in seen and not (a&b)
             and a.bit_count()==b.bit_count()==w and target(p,a,h)==b,"masks")
        need(sum(sites(a))%p==0,"centroid")
        images=orbit(tables,a)
        need(a&m==min(x&m for x in images) and len(set(images))==l,"normalization")
        by[(a&m).bit_count()]+=1
        canonical[min(images)]+=1
        seen.add(a)
    need(all(v==(l if (a&m).bit_count() in (0,l) else 1) for a,v in canonical.items()),"multiplicity")
    expected=blocks(p,m)
    need(len(groups)==l+1,"block list")
    for i,(j,v,d,c) in enumerate(groups):
        need(i==j and v==expected[j] and v>=d>=c==by[j],"block counts")
    head=(2**l-2)//l+2
    total=sum(r[2] for r in groups)
    need(raw.splitlines()[-1]=="done "+" ".join(map(str,[p,second,h,m,head,sum(expected),total,len(seen)])),"summary")
    print("masks",p,second,sum(expected),total,len(seen),len(canonical),flush=True)
    return sorted(canonical),dict(marker=m,heads=head,blocks=groups)


def ceiling(rows):
    audit=runpy.run_path(str(HERE/"even-windings53.py"))
    h=sum(1<<j for j in {pow(t,4,53) for t in range(1,53)})
    full=(1<<53)-1
    good=[]
    for i,a in enumerate(rows):
        b=target(53,a,h)
        if audit["psd"](full^a^b,a):
            good.append([a,b])
        if i and i%50000==0:
            print("Fourier",i,len(good),flush=True)
    print("ceiling",len(rows),len(good),flush=True)
    return good


def peak_test(rows):
    # Sum all 52 cosine series in parallel as nonnegative base-2^64 digits.
    # Every digit is at most 1378*2*2^32.
    from struct import unpack
    bits=32
    scale=1<<bits
    roots=runpy.run_path(str(HERE/"even-windings53.py"))["root_table"](bits)
    full=(1<<53)-1
    h=sum(1<<j for j in {pow(t,4,53) for t in range(1,53)})
    coeff=[]
    for lag in range(1,27):
        cols=[sum((scale+roots[(3*lag*k+53*d)%159][0])<<(64*(k-1)) for k in range(1,53))
              for d in range(3)]
        coeff.append((lag,cols[0]-cols[2],cols[1]-cols[2],53*cols[2]))
    base=sum(col[3] for col in coeff)
    offset=(53-2*1378)*scale
    minimum=53*53*scale
    best=[]
    hist=Counter()
    for a in rows:
        b=target(53,a,h)
        e=full^a^b
        v=base
        for j,x,y,_ in coeff:
            r=53-j
            e1=((e<<j)&full)|(e>>r)
            a1=((a<<j)&full)|(a>>r)
            b1=full^e1^a1
            m=((e1&e)|(a1&a)|(b1&b)).bit_count()
            t=((e1&a)|(a1&b)|(b1&e)).bit_count()
            v+=m*x+t*y
        values=unpack("<52Q",v.to_bytes(52*8,"little"))
        peak=max(values)
        k=1+values.index(peak)
        power=2*peak+offset
        need(power-1378>108*scale,"possible Fourier survivor")
        hist[k]+=1
        if power<minimum:
            minimum=power
            best=[]
        if power==minimum:
            best.append([a,b,k])
    return dict(bits=bits,error=1378,minimum=minimum,leading=best,
                frequencies=[hist[k] for k in range(1,53)])


def control(p,h):
    # The last site of a centered subset is determined by all the others.
    w=(p+1)//3
    tables=dilations(p,h)
    counts=[Counter(),Counter()]
    rows=[]
    markers=(h,image(p,h,2))
    centered=0
    for initial in combinations(range(p-1),w-1):
        end=-sum(initial)%p
        if end<=initial[-1]:
            continue
        centered+=1
        a=(1<<end)+sum(1<<i for i in initial)
        b=target(p,a,h)
        if a&b:
            continue
        images=orbit(tables,a)
        for m,cnt in zip(markers,counts):
            if a&m==min(x&m for x in images):
                cnt[(a&m).bit_count()]+=1
        if a==min(images) and b.bit_count()==w:
            rows.append(a)
    need(centered*p==comb(p,w),"direct count")
    return sorted(rows),counts


def validate(p,case):
    h=sum(1<<j for j in {pow(t,4,p) for t in range(1,p)})
    rows=case["masks"]
    w=(p+1)//3
    tables=dilations(p,h)
    l=len(tables)
    markers=(h,image(p,h,2))
    counts=[Counter(),Counter()]
    need(rows==sorted(set(rows)) and len(case["runs"])==2,"canonical list")
    for a in rows:
        b=target(p,a,h)
        need(0<a<1<<p and a.bit_count()==b.bit_count()==w and not a&b
             and sum(sites(a))%p==0 and a==min(orbit(tables,a)),"representative")
        for marker,cnt in zip(markers,counts):
            k=(a&marker).bit_count()
            cnt[k]+=l if k in (0,l) else 1
    if p<53:
        direct,disjoint=control(p,h)
        need(rows==direct,"small control")
    for s,(m,run,cnt) in enumerate(zip(markers,case["runs"],counts)):
        need(run["marker"]==m and run["heads"]==2+(2**l-2)//l,"marker")
        expected=blocks(p,m)
        need(len(run["blocks"])==len(expected),"length")
        for i,(j,v,d,c) in enumerate(run["blocks"]):
            need(i==j and v==expected[i] and v>=d>=c==cnt[i],"replay counts")
            if p<53:
                need(d==disjoint[s][i],"control disjoint counts")
    print("checked",p,len(rows),flush=True)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def enumerate_case(p,work,binary):
    runs=[]
    for s in (0,1):
        path=work/f"masks-{p}-{s}.txt"
        if not path.exists():
            need(binary is not None,"missing join file")
            part=path.with_suffix(".partial")
            with part.open("wb") as stream:
                subprocess.run([binary,str(p),str(s)],stdout=stream,check=True)
            part.replace(path)
        rows,record=parse(path.read_text(),p,s)
        record["sha256"]=digest(path)
        runs.append(record)
        if s==0:
            first=rows
        else:
            need(first==rows,"different orbit sets")
    return dict(masks=first,runs=runs)


def main():
    parser=ArgumentParser(description=__doc__)
    out=parser.add_mutually_exclusive_group(required=True)
    out.add_argument("--write",type=Path)
    out.add_argument("--compare",type=Path)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--work",type=Path)
    opt=parser.parse_args()
    if (opt.write or opt.binary) and not opt.work:
        parser.error("--work required for enumeration")
    sources=["color-ratio53.cpp","color-ratio53.py","even-windings53.py"]
    pins={f:digest(HERE/f) for f in sources}
    if opt.compare:
        ref=json.loads(gzip.decompress(opt.compare.read_bytes()))
        need(ref["sources"]==pins,"source mismatch")
    if opt.work:
        opt.work.mkdir(parents=True,exist_ok=True)
        exe=opt.binary.resolve() if opt.binary else None
        if exe:
            manifest=opt.work/"config.json"
            cfg=dict(binary=digest(exe),sources=pins)
            if manifest.exists():
                need(json.loads(manifest.read_bytes())==cfg,"changed enumeration")
            else:
                need(not any(opt.work.glob("masks-*.txt")),"untracked work")
                manifest.write_text(json.dumps(cfg,sort_keys=True))
    cases={}
    for p in (11,29,53):
        case=enumerate_case(p,opt.work,exe) if opt.work else ref["cases"][str(p)]
        validate(p,case)
        cases[str(p)]=case
    rows=cases["53"]["masks"]
    good=ceiling(rows)
    need(not good,f"inspect {good[:1]}")
    peak=peak_test(rows)
    print("minimum peak",peak["minimum"],"+/-",peak["error"],"scaled by",1<<peak["bits"])
    data=dict(sources=pins,cases=cases,peak=peak,survivors=good)
    if opt.compare:
        need(ref==data,"receipt mismatch")
    else:
        blob=json.dumps(data,separators=(",",":"),sort_keys=True).encode()
        with opt.write.open("xb") as f:
            f.write(gzip.compress(blob,compresslevel=6,mtime=0))
    print("verified",digest(opt.compare or opt.write))


if __name__=="__main__":
    main()
