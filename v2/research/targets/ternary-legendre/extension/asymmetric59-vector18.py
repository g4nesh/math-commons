"""Audit the four-coset traversal against the reference on every weight-18 shape."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE/"asymmetric59-run18.py"))
require,digest,store = R["require"],R["digest"],R["store"]
CPP = "asymmetric59-vector18.cpp"
SCRIPT = "asymmetric59-vector18.py"
FLAGS = ["-O3","-std=c++17","-mpopcnt","-mpclmul","-mavx512f","-mavx512bw",
         "-mavx512vpopcntdq","-mvpclmulqdq"]
LIMITS = [0,1,2,3,4,5,6,7,32,1001,65536,65537,65538,65539]


def build(dest):
    code = (HERE/"asymmetric59-lift.cpp").read_bytes()
    marker = b"\nint main("
    require(code.count(marker)==1,"reference source")
    with TemporaryDirectory() as folder:
        root = Path(folder)
        (root/"lift-core.hpp").write_bytes(code.split(marker)[0]+b"\n")
        subprocess.run(["c++","-I",root,*FLAGS,HERE/CPP,"-o",dest],check=True,close_fds=False)


def audit(work,reference,vector):
    R["clear"](work)
    require(digest(reference)!=digest(vector),"use different builds")
    front,pins = R["load"](work)
    field = R["L"]["Field"](59)
    rows = []
    with TemporaryDirectory() as folder:
        scratch = Path(folder)/"packet.txt"
        def both(key,limit=None):
            values = []
            for binary in (reference,vector):
                args = [binary,scratch,"--cyclic"]
                if limit is not None:
                    args.append(str(limit))
                raw = subprocess.check_output(args,text=True,close_fds=False)
                if "pair " in raw:
                    store(work/"vector-review.json",dict(key=key,output=raw))
                    raise ValueError("witness for review")
                values.append(raw)
            require(values[0]==values[1],"traversal mismatch")
            return values[0]
        for entry in front:
            R["clear"](work)
            layout,keys = R["tasks"](entry,field)
            first,last = keys[0],keys[-1]
            a = R["packet"](layout,first,scratch)
            stats,hits = R["read"](both(first),layout,*first[1:])
            require(not hits,"witness")
            b = R["packet"](layout,last,scratch)
            partial = sha256()
            for n in LIMITS:
                line = both(last,n)
                require(line.startswith(f"complete 59 phases {59*n} "),"prefix count")
                partial.update(line.encode())
            index = entry["index"]
            rows.append(dict(index=index,first=first,last=last,packets=[a,b],
                             counts=stats,prefixes_sha256=partial.hexdigest()))
            print(index,stats["kernel"],stats["nonzero"],stats["balanced"],flush=True)
    return dict(schema=1,sources={**pins,CPP:digest(HERE/CPP),SCRIPT:digest(HERE/SCRIPT)},
                limits=LIMITS,rows=rows)


if __name__=="__main__":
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
        require(not args.vector.exists(),"use a fresh output path")
        build(args.vector)
    data = audit(args.work,args.reference.resolve(),args.vector.resolve())
    if args.write:
        store(args.write,data)
    else:
        require(data==json.loads(args.compare.read_bytes()),"audit mismatch")
