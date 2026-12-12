"""Check large agreement deviations for period 59 and quadratic-character winding."""
from collections import Counter
from pathlib import Path
import argparse
import json
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
spec=runpy.run_path(str(HERE/"one-split-spectrum.py"))
S=1<<36


def need(test):
    if not test:
        raise ArithmeticError("large agreement deviation")


def counts(last):
    # Place one signed multiplicity at a time, disallowing opposite signs at a site.
    # Key = positive mass and square sum, then negative mass and square sum.
    table=Counter({(0,0,0,0):1})
    for _ in range(2,last+1):
        new=table.copy()
        for (a,b,c,d),v in table.items():
            for i in (1,2,3):
                if b+d+i*i<=11:
                    new[a+i,b+i*i,c,d]+=v
                    new[a,b,c+i,d+i*i]+=v
        table=new
    result={}
    for (a,b,c,d),v in sorted(table.items()):
        m=c-a
        if m in (3,4) and m*m+b+d<=20:
            result[m,a,b,c,d]=[table[a,b,0,0],table[0,0,c,d],v]
    return result


def direct(grid):
    # Independent control on signed vectors supported in [1,13].
    # Compare complete surviving lists, including patterns with multiplicity.
    def fill(a,need_sum,budget):
        if abs(need_sum)>budget:
            return
        if len(a)==13:
            if not need_sum:
                yield a+(0,)*16
            return
        for t in range(-3,4):
            if t*t<=budget:
                yield from fill(a+(t,),need_sum-t,budget-t*t)
    waves=[[grid[i*k%59] for i in range(1,14)] for k in range(1,30)]
    tally=Counter()
    hits=set()
    for m in (3,4):
        for a in fill((m,),-m,20-m*m):
            pos=[x for x in a[1:] if x>0]
            neg=[x for x in a[1:] if x<0]
            tally[m,sum(pos),sum(x*x for x in pos),-sum(neg),sum(x*x for x in neg)]+=1
            if all(abs(sum(x*y for x,y in zip(a,w)))<=12*S+14 for w in waves):
                hits.add(a)
    need(tally=={k:v[2] for k,v in counts(13).items()})
    need(0<len(hits)<sum(tally.values()))
    return hits


def run(binary,scale,grid,control=None):
    want=counts(29 if control is None else 13)
    args=[str(binary.resolve()),str(scale)]
    if control is not None:
        args.append("control")
    raw=subprocess.check_output(args,input=" ".join(map(str,grid)),text=True)
    rows={}
    hits=set()
    lines=raw.splitlines()
    for line in lines[:-1]:
        tag,*vals=line.split()
        t=tuple(map(int,vals))
        if tag=="H":
            need(len(t)==29 and t not in hits)
            hits.add(t)
        else:
            k=t[:5]
            need(tag=="S" and k in want and k not in rows and len(t)==9)
            need(list(t[5:7])==want[k][:2])
            need(0<=t[8]<=t[7]<=want[k][2])
            rows[k]=list(t[7:])
    need(rows.keys()==want.keys())
    coarse,fine=[sum(v[j] for v in rows.values()) for j in (0,1)]
    need(lines[-1]==f"T {coarse} {fine}" and len(hits)==fine)
    if control is not None:
        need(hits==control)
    else:
        need(not hits)
    print(scale,"control" if control is not None else "full",len(rows),coarse,fine)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    opts=parser.parse_args()
    grid=spec["physical_grid"](59)[::3]
    need(spec["SCALE"]==S and len(grid)==59 and grid[0]==2*S)
    need(133**2<177*100)
    if opts.controls:
        control=direct(grid)
        for scale in (8,16):
            run(opts.binary,scale,grid,control)
    rows=counts(29)
    for scale in (8,16):
        for key,info in run(opts.binary,scale,grid).items():
            rows[key].extend(info)
    data=[list(k)+v for k,v in sorted(rows.items())]
    need(data==json.loads((HERE/"character-extremes59.json").read_text()))
    print("disjoint patterns",sum(v[2] for v in rows.values()))


if __name__=="__main__":
    main()
