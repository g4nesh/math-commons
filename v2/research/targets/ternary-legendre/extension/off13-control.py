"""Compare two representative operators with the archived translation list."""
from pathlib import Path
import argparse
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"off13.py"))
need = M["need"]


def compare(binary,p):
    u = M["SHORT"]["masks"](p)[0]
    r = M["Ring"](p,u)
    translated = json.loads(gzip.decompress((HERE/f"translate13-{p}-masks.json.gz").read_bytes()))
    seeds = translated[0][0]
    target = {r.rot(e,i) for i in range(p) for e in seeds}
    need(len(target)==p*len(seeds),"earlier orbits")
    raw = M["run"](binary,r,1,M["LIMIT"])
    _,groups,hits = M["parse"](r,1,M["LIMIT"],raw)
    need(not hits and set(groups[0]+groups[1])==target,"independent translation test")
    print("matched",p,u,len(seeds),len(target))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    args = parser.parse_args()
    compare(args.binary.resolve(),args.period)
