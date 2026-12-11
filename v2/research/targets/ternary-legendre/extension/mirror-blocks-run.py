"""Checkpoint the short blocks for reflected corresponding colors at 53 and 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"mirror-blocks.py"))
need = M["need"]
NAMES = ("mirror-blocks.cpp", "mirror-blocks.py", "mirror-blocks-run.py",
         "binary-unitary-census59.txt", "binary-unitary-53-13.json")
CHUNK = 128


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def sources():
    return {name:digest(HERE/name) for name in NAMES}


def masks(p):
    if p==59:
        lines = (HERE/"binary-unitary-census59.txt").read_text().splitlines()
        out = [int(s.split()[3]) for s in lines if s.startswith("minimum 13 ")]
    else:
        data = json.loads((HERE/"binary-unitary-53-13.json").read_bytes())
        out = [int(s.split()[3]) for text in data["cuts"].values()
               for s in text.splitlines() if s.startswith("unit 53 13 ")]
    need(len(set(out))==len(out)=={53:7,59:4}[p], "operator count")
    return sorted(out)


def store(path, data):
    if path.exists():
        need(path.read_text()==data, "conflicting checkpoint")
        return
    tmp = path.with_suffix(f".{os.getpid()}.partial")
    tmp.write_text(data)
    tmp.replace(path)


def dump(data):
    return json.dumps(data,indent=2,sort_keys=True)+"\n"


def group(root, p, u, limit, binary):
    folder = root/f"{p}-{u}"
    folder.mkdir(exist_ok=True)
    ring = M["Ring"](p,u)
    path = folder/"inventory.txt"
    if not path.exists():
        need(binary,"missing inventory")
        store(path,M["command"](binary,"list",p,u,limit))
    dist,blocks = ring.inventory(path.read_text(),limit)
    keys = sorted(blocks)
    totals = {w:{s:[0]*7 for s in ("C","S")} for w in range(1,limit+1)}
    dims = Counter()
    stream = sha256()
    for start in range(0,len(keys),CHUNK):
        need(not (root/"witness.txt").exists(), "witness pending")
        part = {t:blocks[t] for t in keys[start:start+CHUNK]}
        file = folder/f"batch-{start:07d}.txt"
        if file.exists():
            raw = file.read_text()
        else:
            need(binary,"missing batch")
            try:
                raw = M["command"](binary,"solve",p,u,masks=part)
            except subprocess.CalledProcessError as exc:
                if "pair " in exc.stdout:
                    store(root/"witness.txt",f"{p} {u}\n"+exc.stdout)
                raise
        done = ring.results(raw,part)
        for t,item in done.items():
            dims[blocks[t]] += 1
            for tag,counts in item.items():
                row = totals[t.bit_count()][tag]
                for j,v in enumerate(counts):
                    row[j] += v
        if not file.exists():
            store(file,raw)
        stream.update(raw.encode())
        if binary and start%(CHUNK*4)==0:
            print("processed",p,u,start+len(part),len(keys),flush=True)
    need(len(list(folder.glob("batch-*.txt")))==(len(keys)+CHUNK-1)//CHUNK,"extra batch")
    usable = {str(w):data for w,data in totals.items() if dist[w]}
    print("verified",p,u,len(keys),{tag:[sum(col) for col in zip(*(totals[w][tag]
          for w in totals))] for tag in ("C","S")},flush=True)
    return dict(support=u,weights=dist,blocks=len(keys),dimensions={str(d):n for d,n in sorted(dims.items())},
                inventory_sha256=digest(path),cases_sha256=stream.hexdigest(),by_weight=usable)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--limit",type=int,default=12)
    parser.add_argument("--binary",type=Path)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    root = args.work
    root.mkdir(exist_ok=True,parents=True)
    binary = args.binary.resolve() if args.binary else None
    need(1<=args.limit<=args.period//2,"block limit")
    config = dict(schema=1, sources=sources(), limit=args.limit)
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"witness pending")
        manifest = root/"manifest.json"
        if binary:
            M["small"](binary)
            store(manifest,dump(dict(config=config,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==config,"changed search")
        rows = [group(root,args.period,u,args.limit,binary) for u in masks(args.period)]
        data = dict(config=config,period=args.period,rows=rows)
        if args.write:
            store(args.write,dump(data))
        else:
            need(data==json.loads(args.compare.read_bytes()),"receipt mismatch")


if __name__ == "__main__":
    main()
