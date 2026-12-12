"""Compare four-coset and single-coset traversal for every asymmetric weight-17 shape."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE/"asymmetric59-run17.py"))
need,digest,canonical = [R[k] for k in ("require","digest","canonical")]
CPP = "asymmetric59-vector17.cpp"
SCRIPT = "asymmetric59-vector17.py"
FLAGS = ["-O3","-std=c++17","-mpopcnt","-mpclmul","-mavx512f","-mavx512bw",
         "-mavx512vpopcntdq","-mvpclmulqdq"]
LIMITS = [0,1,2,3,4,5,6,7,32,1001,65536,65537,65538,65539]


def build(dest):
    # Share the input checks, scalar controls and directed lag tests verbatim.
    code = (HERE/"asymmetric59-lift.cpp").read_bytes()
    marker = b"\nint main("
    need(code.count(marker)==1,"unexpected reference source")
    with TemporaryDirectory() as folder:
        root = Path(folder)
        (root/"lift-core.hpp").write_bytes(code.split(marker)[0]+b"\n")
        subprocess.run(["c++","-I",root,*FLAGS,HERE/CPP,"-o",dest],check=True)


def compare(reference,vector,packet,limit=None):
    args = [packet,"--cyclic"]+([str(limit)] if limit is not None else [])
    raw = subprocess.check_output([reference,*args],text=True,close_fds=False)
    need(raw==subprocess.check_output([vector,*args],text=True,close_fds=False),"counter mismatch")
    return raw


def audit(work,reference,vector):
    need(reference.read_bytes()!=vector.read_bytes(),"use different builds")
    front,pins = R["load"](work)
    field = R["L"]["Field"](59)
    rows = []
    with TemporaryDirectory() as folder:
        scratch = Path(folder)/"packet.txt"
        for entry in front:
            layout,keys = R["tasks"](entry,field)
            key = keys[0]
            index,neg,deficit = key
            results = []
            for pos in (0,len(keys)-1):
                _,n,d = keys[pos]
                data = layout.prepare(n,d)
                need(not data["zero"] and data["common"]==[14,14,14],"packet domain")
                R["L"]["save_packet"](data,scratch,cyclic=True)
                results.append(digest(scratch))
                if not pos:
                    raw = compare(reference,vector,scratch)
                    stats,hits = R["read"](raw,layout,neg,deficit)
                    if hits:
                        R["store"](work/"witness.json",dict(key=key,pairs=hits,stats=stats))
                        raise RuntimeError("physical pair, check witness")
                else:
                    partial = sha256()
                    for ncosets in LIMITS:
                        line = compare(reference,vector,scratch,ncosets)
                        if "pair " in line:
                            R["store"](work/"vector-review.json",dict(key=keys[pos],output=line))
                            raise RuntimeError("possible pair in partial traversal")
                        need(line.startswith(f"complete 59 phases {59*ncosets} "),"prefix count")
                        partial.update(line.encode())
            rows.append(dict(index=index,first=key,last=keys[-1],packets=results,
                             counts=stats,prefixes_sha256=partial.hexdigest()))
            print(index,stats["kernel"],stats["nonzero"],stats["balanced"],flush=True)
    return dict(schema=1,sources={**pins,CPP:digest(HERE/CPP),SCRIPT:digest(HERE/SCRIPT)},
                limits=LIMITS,rows=rows)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("reference",type=Path)
    parser.add_argument("vector",type=Path)
    parser.add_argument("--build",action="store_true")
    out = parser.add_mutually_exclusive_group(required=True)
    out.add_argument("--write",type=Path)
    out.add_argument("--compare",type=Path)
    args = parser.parse_args()
    if args.build:
        need(not args.vector.exists(),"choose a fresh build path")
        build(args.vector)
    need(not any((args.work/f).exists() for f in ("witness.json","vector-review.json")),
         "pending witness review")
    data = audit(args.work,args.reference.resolve(),args.vector.resolve())
    if args.write:
        R["store"](args.write,data)
    else:
        need(data==json.loads(args.compare.read_bytes()),"audit mismatch")


if __name__=="__main__":
    main()
