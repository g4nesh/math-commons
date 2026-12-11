"""Rejoin every marked mask with any filling passing the first eight nonzero lags."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
CHECK = runpy.run_path(str(HERE/"reflected59-check.py"))
W, need = CHECK["WORKER"], CHECK["need"]


def select(work, row):
    u, k = row["support"], row["weight"]
    folder = work/f"{u}-{k}"
    source = folder/"cases.txt"
    need(W["digest"](source)==row["inventory_sha256"], "changed inventory")
    stream = sha256()
    totals = [0]*32
    selected = []
    count = 0
    with source.open("rb") as inputs:
        for path in sorted(folder.glob("block-*.txt.gz")):
            need(path.name==f"block-{count:06d}.txt.gz", "block order")
            raw = gzip.decompress(path.read_bytes())
            stream.update(raw)
            for line in raw.splitlines():
                a,b,_,d,possible = map(int,next(inputs).split())
                tag,*tokens = line.split()
                x,y,h,*values = map(int,tokens)
                need(tag==b"case" and (a,b,d)==(x,y,h) and len(values)==32 and
                     values[0]==(possible<<d) and values[-1]==0 and
                     all(i>=j for i,j in zip(values,values[1:])), "case counts")
                count += 1
                totals = [i+j for i,j in zip(totals,values)]
                if values[10]:
                    selected.append(line.decode())
        need(next(inputs).startswith(b"inventory ") and not inputs.read(), "coverage")
    need(count==row["admitted"] and stream.hexdigest()==row["cases_sha256"]
         and totals==row["counters"], "wrong case digest or sum")
    return selected


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    parser.add_argument("audit",type=Path)
    parser.add_argument("--work",type=Path,help="also reselect from the stored completion blocks")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    if not args.work and not args.compare:
        parser.error("supply completed blocks or a saved selection")
    rows = CHECK["load"](args.receipt,"complete")
    selections = {}
    saved = json.loads(args.compare.read_bytes()) if args.compare else {}
    for row in rows:
        u,k = row["support"],row["weight"]
        key = f"{u}-{k}"
        need(key not in selections, "duplicate group")
        if args.work:
            lines = select(args.work,row)
        else:
            lines = saved[key]
        masks = [int(line.split()[1]) for line in lines]
        need(len(masks)==len(set(masks)) and all(int(line.split()[14])>0 for line in lines),
             "finalist masks or cutoff")
        observed = W["run"](args.audit.resolve(),"join",u,k,masks).decode().splitlines()
        need(observed==lines, "independent transitions")
        sums = [sum(int(line.split()[i+4]) for line in lines) for i in range(8+2,32)]
        need(sums==row["counters"][10:], "finalist totals")
        selections[key] = lines
        print(k,u,"marked masks",len(lines),"from shift 8",sums,flush=True)
    if args.write:
        W["store"](args.write,(json.dumps(selections,sort_keys=True,indent=2)+"\n").encode())
    if args.compare:
        need(saved == selections, "changed selection")


if __name__ == "__main__":
    main()
