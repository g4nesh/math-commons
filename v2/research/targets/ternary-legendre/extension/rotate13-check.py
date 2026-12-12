"""Rebuild the traversal order and check the inverse and all balanced rotated sums."""
from argparse import ArgumentParser
from collections import Counter
from functools import reduce
from hashlib import sha256
from operator import xor
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE/"rotate13.py"))
need,bits = R["need"], R["bits"]


def key(word):
    a,b,x,y = word
    sites = list(bits(a|b))
    code = [(a>>i&1)+2*(b>>i&1) for i in sites]
    return sites,reduce(xor,code[:len(code)//2]),code


def line(name,values):
    return name+" "+" ".join(map(str,values))+"\n"


def group(p,d,row):
    u = row["support"]
    cases = R["T"]["plan"](p,u)
    need(len(cases)==len(row["cases"]),"shift count")
    stream = sha256()
    saved = []
    failures = Counter()
    for (v,shifts),record in zip(cases,row["cases"]):
        r = R["Ring"](p,v)
        q,n,*stats = record
        need(q==shifts[0] and n==len(shifts) and stats[-1]==0,"shift or positive case")
        words = [fields for i,*fields in row["balanced"] if i==q]
        saved.extend([q,*w] for w in words)
        text = "".join(line("word",w) for w in sorted(words,key=key))
        text += line("done",[p,v,d,*stats])
        stream.update(text.encode())
        need(R["parse"](text,r,d)==(stats,sorted(map(tuple,words))),"balanced list")
        for a,b,x,y in words:
            f,g = r.all^y,r.all^x
            t,s = f^b,g^a
            def skew(j):
                return sum((r.rot(m,j)&z).bit_count()-(r.rot(z,j)&m).bit_count()
                           for m,z in ((f,g),(t,s)))
            j = next((i for i in range(1,p//2+1) if skew(i)),0)
            failures[j] += 1
    need(saved==row["balanced"] and stream.hexdigest()==row["sha256"],"ordered stream")
    totals = [sum(col) for col in zip(*(rec[4:] for rec in row["cases"]))]
    need(totals==row["totals"] and failures[0]==totals[-2],"totals")
    return failures


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts",type=Path,nargs="+")
    for file in parser.parse_args().receipts:
        data = json.loads(file.read_bytes())
        p,d,rows = (data[k] for k in ("period","distance","rows"))
        need(p in (53,59) and d in (5,6,7) and data["config"]==R["config"](),"scope")
        need([row["support"] for row in rows]==R["SHORT"]["masks"](p),"supports")
        counts = Counter()
        for row in rows:
            counts.update(group(p,d,row))
        print(p,d,[sum(col) for col in zip(*(row["totals"] for row in rows))],
              "first skew failures",dict(sorted(counts.items())),flush=True)


if __name__=="__main__":
    main()
