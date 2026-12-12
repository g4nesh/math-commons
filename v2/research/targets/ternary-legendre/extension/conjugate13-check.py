"""Reconstruct both output streams and verify pattern coverage for conjugate reversals."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"conjugate13.py"))
need,Ring = M["need"],M["Ring"]


def check(inv,file):
    data = json.loads(file.read_bytes())
    p,d,rows = (data[k] for k in ("period","distance","rows"))
    if d==13:
        extra = runpy.run_path(str(HERE/"conjugate13-extend.py"))
        inv,config = extra["inventory"](),extra["config"]()
    else:
        need(9<=d<=12,"distance")
        config = M["config"]()
    need(p in (53,59) and data["config"]==config,"parameters")
    need([r["support"] for r in rows]==M["I"]["SHORT"]["masks"](p),"support order")
    actual = []
    for row,source in zip(rows,inv[str(p)],strict=True):
        u = row["support"]
        need(source["support"]==u,"support")
        r = Ring(p,u)
        all_keys = {(h,t) for n,h,t in source["items"] if n==d}
        keys = sorted((h,t) for h,t in all_keys if t<t^h)
        need(2*len(keys)==len(all_keys) and all((h,h^t) in all_keys for h,t in keys),
             "conjugates")
        stream = sha256()
        for key,record in zip(keys,row["cases"],strict=True):
            h,t = key
            need(h and (h|t).bit_count()==d and r.star(r.image(t))==t^h,"difference")
            runs = []
            for mode in (0,1):
                counts = record[:8]+(record[-1] if mode else record[8:-1])
                raw = "done "+" ".join(map(str,[h,t^h if mode else t,*counts]))+"\n"
                stream.update(raw.encode())
                runs.append(M["parse"](raw,r,mode,[key])[key])
            need(M["checked"](r,key,*runs)==record,"reduction")
            actual.append(record)
        need(stream.hexdigest()==row["sha256"],"stream")
    low = [sum(column) for column in zip(*(c[1:-1] for c in actual))]
    high = [sum(column) for column in zip(*(c[-1] for c in actual))]
    print(p,d,len(actual),low[:7],"increasing",low[7:15],"decreasing",high[:8],flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts",nargs="+",type=Path)
    inv = json.loads((HERE/M["INV"]).read_bytes())
    need(inv["limit"]==12 and all(M["digest"](HERE/f)==v for f,v in inv["sources"].items()),
         "inventory sources")
    for path in parser.parse_args().receipts:
        check(inv,path)


if __name__=="__main__":
    main()
