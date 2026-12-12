"""Primitive binary phases of a shared color with order dividing 785 up to shifts."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import fcntl
import gzip
import json
import os
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
M=runpy.run_path(str(HERE/"mirror-colors.py"))
need,digest,store,dump=(M[s] for s in ("need","digest","store","dump"))
P=53
STEP=1<<20
SIZE=1<<26


def multiply(a,b):
    out=0
    while a:
        out^=b<<((a&-a).bit_length()-1)
        a&=a-1
    return (out&((1<<P)-1))^(out>>P)


def power(a,n):
    out=1
    while n:
        if n&1:
            out=multiply(out,a)
        n//=2
        a=multiply(a,a)
    return out


def plan():
    # (1+Z+Z^3)^((2^52-1)/785) in F_2[Z]/(Z^53-1).
    g=power(11,((1<<52)-1)//785)
    need(g==7724467423330782 and power(g,785)==1 and
         power(g,157)!=1 and power(g,5)!=1,"generator")
    seen=set()
    classes=[]
    for i in range(785):
        x=power(g,i)
        if x in seen:
            continue
        orbit=set()
        while x not in orbit:
            orbit.add(x)
            x=multiply(x,x)
        need(not seen&orbit,"overlapping orbits")
        seen.update(orbit)
        u=min(orbit)
        order=next(q for q in (1,5,157,785) if power(u,q)==1)
        need(len(orbit)=={1:1,5:4,157:52,785:52}[order],"dilations")
        need(multiply(u,power(u,1<<26))==1,"norm")
        if order==5:
            need(u.bit_count()==13 and 796115423306754 in orbit,"quartic representative")
        if order>5:
            classes.append((order,u.bit_count(),u))
    need(len(seen)==785 and Counter(t[0] for t in classes)=={157:3,785:12},"inventory")
    return sorted(classes)


def run_group(exe,work,item,saved):
    order,weight,u=item
    check=M["Audit"](P,u)
    stream=sha256()
    data=[]
    totals=[0]*7
    fixed=[0,0]
    if work:
        folder=work/str(u)
        folder.mkdir(exist_ok=True)
    for start in range(0,SIZE,STEP):
        stop=start+STEP
        if work:
            need(not (work/"witness.txt").exists(),"pending witness")
            f=folder/f"{start:08d}.txt"
            if f.exists():
                raw=f.read_text()
            else:
                need(exe,"missing range")
                try:
                    raw=M["command"](exe,P,u,start,stop)
                except subprocess.CalledProcessError as exc:
                    if "pair " in exc.stdout:
                        store(work/"witness.txt",f"{u} {start} {stop}\n"+exc.stdout)
                    raise
        else:
            raw=saved["ranges"][start//STEP]
        dist,_,counts,_=check.parse(raw,start,stop)
        for j in range(2):
            fixed[j]+=dist[17+j]
        for v in counts.values():
            for j,x in enumerate(v):
                totals[j]+=x
        stream.update(raw.encode())
        data.append(raw)
        if work and not f.exists():
            store(f,raw)
            if stop%(STEP*8)==0:
                print("range",u,stop//STEP,SIZE//STEP,totals,flush=True)
    need(not totals[-1] and len(data)==64,"physical hit or missing ranges")
    print("verified",order,u,fixed,totals,flush=True)
    return dict(order=order,weight=weight,support=u,fixed=fixed,totals=totals,
                sha256=stream.hexdigest(),ranges=data)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--begin",type=int,default=0)
    ap.add_argument("--end",type=int,default=15)
    ap.add_argument("--work",type=Path)
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--controls",action="store_true")
    output=ap.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    a=ap.parse_args()
    work=a.work
    exe=a.binary.resolve() if a.binary else None
    need((not exe or work) and (not a.controls or exe) and (work or a.compare),"options")
    ops=plan()
    need(0<=a.begin<a.end<=len(ops),"operator range")
    pins={name:digest(HERE/name) for name in ("shared-phase53.py","mirror-colors.cpp",
                              "mirror-colors.py","mirror-blocks.py","mirror-blocks-run.py")}
    saved=json.loads(gzip.decompress(a.compare.read_bytes())) if a.compare else None
    if work:
        work.mkdir(exist_ok=True,parents=True)
        guard=(work/"worker.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        path=work/"plan.json"
        if exe:
            store(path,dump(dict(sources=pins,binary=digest(exe))))
        need(json.loads(path.read_text())["sources"]==pins,"source drift")
    if a.controls:
        M["controls"](exe)
    rows=[]
    for i in range(a.begin,a.end):
        row=run_group(exe,work,ops[i],saved["rows"][i-a.begin] if saved else None)
        rows.append(row)
    result=dict(sources=pins,period=P,begin=a.begin,end=a.end,step=STEP,rows=rows)
    if a.compare:
        need(saved==result,"receipt mismatch")
    else:
        data=json.dumps(result,separators=(",",":"),sort_keys=True).encode()
        if a.write.exists():
            need(gzip.decompress(a.write.read_bytes())==data,"conflicting receipt")
        else:
            temp=a.write.with_suffix(f".{os.getpid()}.pending")
            temp.write_bytes(gzip.compress(data,compresslevel=6,mtime=0))
            temp.replace(a.write)


if __name__=="__main__":
    main()
