"""Match reflected survivors of the cross-row and within-row affine enumerations."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
CROSS = runpy.run_path(str(HERE/"off13.py"))
WITHIN = runpy.run_path(str(HERE/"inside13.py"))
need,Ring,bits = CROSS["need"],CROSS["Ring"],CROSS["bits"]


def read(p,stem,driver):
    root = HERE/f"{stem}-{p}"
    receipt = json.loads(root.with_suffix(".json").read_bytes())
    raw = gzip.decompress(root.with_name(root.name+"-masks.json.gz").read_bytes())
    need(receipt["config"]==driver["config"]() and receipt["period"]==p and
         sha256(raw).hexdigest()==receipt["archive_sha256"],"pins and archive")
    groups = json.loads(raw)
    units = driver["SHORT"]["masks"](p)
    need([row["support"] for row in receipt["rows"]]==units and len(groups)==len(units),
         "complete support list")
    return list(zip(receipt["rows"],groups))


def check(p):
    cross = read(p,"off13",CROSS)
    within = read(p,"inside13",WITHIN)
    scales = CROSS["scales"](p)
    need(scales==WITHIN["scales"](p) and
         sorted(p-pow(s,-1,p) for s in scales)==scales,"scale permutation")
    total = 0
    for (outer,off),(inner,same) in zip(cross,within,strict=True):
        u = outer["support"]
        r = Ring(p,u)
        # A matched dilation must fix the operator after centering its support.
        c0 = sum(bits(u))*pow(u.bit_count(),-1,p)%p
        centered = r.rot(u,(-c0)%p)
        stable = [v for v in range(1,p) if WITHIN["dilate"](p,v,centered)==centered]
        if len(stable)>1:
            need(p==53 and not c0 and len(stable)==13,"unexpected support symmetry")
        matched = []
        for first,row,lists in ((True,outer,off),(False,inner,same)):
            need(row["support"]==u and [c["scale"] for c in row["cases"]]==scales,"operator")
            group = {}
            for case,entries in zip(row["cases"],lists,strict=True):
                s = case["scale"]
                if first:
                    marks = entries[0]+entries[1]
                    counts = [sum(col) for col in zip(*case["counts"])]
                    a = p-pow(s,-1,p)
                else:
                    marks = entries
                    counts = case["counts"]
                    a = s
                need(counts[-3]==len(marks)==len(set(marks)) and counts[-1]==0,"size")
                found = set()
                for e in marks:
                    b = r.image(e)
                    t = (sum(bits(e))+sum(bits(b)))*pow(r.h,-1,p)%p
                    if r.rot(r.star(e),t)!=b:
                        continue
                    f = (CROSS["complete"](r,s,e)[1] if first else WITHIN["dilate"](p,s,e))
                    g = r.image(f)
                    if r.rot(r.star(f),t)!=g:
                        continue
                    need(e.bit_count()==f.bit_count()==r.h and not (e&f or b&g),"partition")
                    need(a in stable,"multiplier outside stabilizer")
                    c = t*pow(1-a,-1,p)%p if first else 0
                    x,y = r.rot(e,(-c)%p),r.rot(f,(-c)%p)
                    need(WITHIN["dilate"](p,a,x)==y and x not in found,"transport")
                    need((t-2*c)%p==0,"nonzero reflection parameter")
                    found.add(x)
                # A simultaneous reflection automatically passes the skew test.
                need(len(found)==counts[-2],"additional skew survivors")
                group[a] = found
            matched.append(group)
        need(matched[0]==matched[1],"different reflected sets")
        for items in matched[0].values():
            for e in items:
                orbit = {WITHIN["dilate"](p,v,e) for v in stable}
                need(len(orbit)==len(stable) and orbit<=items,"orbit closure")
        sizes = {a:len(v) for a,v in matched[0].items() if v}
        total += sum(sizes.values())
        print(p,u,sizes,flush=True)
    print("total",p,total)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    check(parser.parse_args().period)
