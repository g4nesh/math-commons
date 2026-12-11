"""Join two unrestricted halves for both ends of every list and all excess-nullity cases."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
CHECK = runpy.run_path(str(HERE/"reflected59-check.py"))
W = CHECK["WORKER"]
need = W["need"]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="directory prepared by reflected59.py")
    parser.add_argument("solver", type=Path)
    parser.add_argument("audit", type=Path)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write", type=Path)
    output.add_argument("--compare", type=Path)
    args = parser.parse_args()
    receipts = []
    for k in (19,20):
        groups = CHECK["inventory"](k)
        for u, (metadata, _) in groups.items():
            folder = args.work/f"{u}-{k}"
            need(W["digest"](folder/"cases.txt")==metadata["inventory_sha256"], "inventory")
            _,cases = W["inventory"](folder,None,None,u,k)
            selected = [case for i,case in enumerate(cases)
                        if i < 8 or i >= len(cases)-8 or case[2] > 39-k]
            raw = W["solve"](folder,args.solver.resolve(),u,k,selected)
            other = W["run"](args.audit.resolve(),"join",u,k,[s[0] for s in selected])
            need(raw==other, "two-list counters")
            totals = W["read"](raw,selected)
            print("checked",k,u,len(selected),totals[:4],flush=True)
            receipts.append(dict(weight=k,support=u,count=len(selected),counters=totals,
                                 rows_sha256=sha256(raw).hexdigest()))
    out = dict(sources=W["pins"](),groups=receipts)
    if args.write:
        W["store"](args.write,(json.dumps(out,indent=2,sort_keys=True)+"\n").encode())
    else:
        need(json.loads(args.compare.read_bytes())==out, "control receipt")


if __name__ == "__main__":
    main()
