"""Check the compact mask lists and the two odd moment obstructions."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"translated59.py"))
need = M["need"]


def stage(e,d,t):
    # Sum (x-y)^k with signed x in D-T and y in E. A symmetric
    # difference histogram has zero odd moments modulo the period.
    def moments(mask):
        indices = [i for i in range(59) if mask>>i&1]
        return [sum(i**k for i in indices) for k in range(4)]
    u = moments(e)
    v = [x-y for x,y in zip(moments(d),moments(t))]
    if (v[1]*u[0]-v[0]*u[1])%59:
        return 1
    value = v[3]*u[0]-3*v[2]*u[1]+3*v[1]*u[2]-v[0]*u[3]
    need(value%59, "both odd moments vanished")
    return 3


def readwork(work,row):
    result = None
    for record in row["cuts"]:
        name = "-".join(map(str,(*row["key"],record["cutoff"])))+".txt"
        data = (work/name).read_bytes()
        need(sha256(data).hexdigest()==record["sha256"],"batch digest")
        masks = sorted(int(s.split()[1]) for s in data.splitlines() if s.startswith(b"triple "))
        need(result is None or masks==result,"different masks")
        result = masks
    return result


def run(args):
    result = json.loads((HERE/"translated59-results.json").read_bytes())
    need(result["config"]==M["config"](), "search configuration")
    keys = [list(k) for p in (11,59) for k in M["groups"](p)]
    need(keys==[r["key"] for r in result["rows"]], "parameter list")
    groups = [r for r in result["rows"] if r["key"][0]==59]
    if args.work:
        words = [readwork(args.work,r) for r in groups]
        text = "".join(" ".join(map(str,x))+"\n" for x in words)
        if args.write:
            M["record"](args.write,text)
        else:
            need((HERE/"translated59-masks.txt").read_text()==text, "mask file")
    else:
        need(not args.write,"need batch directory to write")
        words = [list(map(int,s.split())) for s in (HERE/"translated59-masks.txt").read_text().splitlines()]
    need(len(words)==len(groups),"group count")
    count = left = 0
    for row,masks in zip(groups,words):
        p,sign,n,a,b = row["key"]
        ring = M["Ring"](p,sign)
        need(masks==sorted(set(masks)) and len(masks)==row["balanced"] and
             not row["skew"] and not row["pairs"], "mask count")
        triples = []
        third = 0
        for e in masks:
            d,t = ring.image(e,a,-1),ring.image(e,b,1)
            need(ring.check(e,d,t,n,a,b)==(False,False), "digit recount")
            third += stage(e,d,t)==3
            triples.append((e,d,t))
        need(sha256(M["dump"](triples).encode()).hexdigest()==row["triples_sha256"],"triple digest")
        print(sign,n,a,b,len(masks),third)
        count += len(masks)
        left += third
    print("first moment exclusions",count-left,"third moment exclusions",left)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path)
    parser.add_argument("--write",type=Path)
    run(parser.parse_args())
