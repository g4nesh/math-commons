"""Run the distance-13 extension without changing the earlier search or its checkpoints."""
from argparse import ArgumentParser
from pathlib import Path
import fcntl
import json
import os
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"conjugate13.py"))
need,digest,dump,store = [M[k] for k in ("need","digest","dump","store")]
INV = "conjugate13-through13.json"


def config():
    return dict(schema=2,sources={**M["config"]()["sources"],
                INV:digest(HERE/INV),"conjugate13-extend.py":digest(Path(__file__))})


def inventory():
    inv = json.loads((HERE/INV).read_bytes())
    old = json.loads((HERE/M["INV"]).read_bytes())
    need(inv["limit"]==13 and old["limit"]==12 and
         inv["sources"]==old["sources"] and
         all(digest(HERE/f)==v for f,v in inv["sources"].items()),"inventory sources")
    for p in (53,59):
        groups = inv[str(p)]
        need([row["support"] for row in groups]==M["I"]["SHORT"]["masks"](p),"support list")
        for row,before in zip(groups,old[str(p)],strict=True):
            keep = [item for item in row["items"] if item[0]<=12]
            need(dict(row,items=keep)==before,"earlier difference patterns")
            keys = {(h,t) for d,h,t in row["items"] if d==13}
            need(len(keys)+len(keep)==len(row["items"]) and
                 sorted(row["items"])==row["items"] and
                 all(h and (h|t).bit_count()==13 and (h,t^h) in keys for h,t in keys),
                 "extension order and conjugates")
    return inv


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    p,root = args.period,args.work
    binary = args.binary.resolve() if args.binary else None
    need(not args.controls or binary,"controls require an executable")
    root.mkdir(exist_ok=True,parents=True)
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        inv = inventory()
        manifest = root/"manifest.json"
        settings = config()
        if binary:
            store(manifest,dump(dict(config=settings,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==settings,"work pins")
        if args.controls:
            M["small"](binary)
        rows = [M["group"](root,p,13,row,binary) for row in inv[str(p)]]
        cases = [entry for row in rows for entry in row["cases"]]
        need(cases and all(not c[-2] and not c[-1][-1] for c in cases),"positive result")
        print("total",p,13,len(cases),[sum(col) for col in zip(*(c[1:-1] for c in cases))],flush=True)
        data = dict(config=settings,period=p,distance=13,rows=rows)
        if args.write:
            store(args.write,dump(data))
        else:
            need(data==json.loads(args.compare.read_bytes()),"receipt mismatch")


if __name__=="__main__":
    main()
