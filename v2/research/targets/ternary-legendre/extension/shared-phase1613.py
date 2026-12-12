"""Primitive binary phases of a shared color with order 1613 modulo shifts."""
from argparse import ArgumentParser
from pathlib import Path
from math import isqrt
import fcntl
import gzip
import json
import os
import runpy

HERE=Path(__file__).resolve().parent
base=runpy.run_path(str(HERE/"shared-phase53.py"))
M,P,STEP=base["M"],base["P"],base["STEP"]
need,digest,store,dump=(M[s] for s in ("need","digest","store","dump"))
multiply,power,run_group=(base[s] for s in ("multiply","power","run_group"))


def plan():
    d=1613
    need(all(d%i for i in range(2,isqrt(d)+1)),"prime order")
    g=power(11,((1<<52)-1)//d)
    need(g==1489129381058730 and power(g,d)==1,"generator")
    remaining={power(g,i) for i in range(1,d)}
    need(len(remaining)==1612 and 1 not in remaining,"subgroup")
    classes=[]
    while remaining:
        u=min(remaining)
        orbit={power(u,1<<i) for i in range(52)}
        need(len(orbit)==52 and orbit<=remaining,"dilations")
        need(multiply(u,power(u,1<<26))==1,"norm")
        classes.append((d,u.bit_count(),u))
        remaining-=orbit
    need(len(classes)==31,"inventory")
    return sorted(classes)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--begin",type=int,default=0)
    ap.add_argument("--end",type=int,default=31)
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
    pins={name:digest(HERE/name) for name in ("shared-phase1613.py","shared-phase53.py","mirror-colors.cpp",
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
