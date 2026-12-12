"""Reconstruct the four balanced exact-skew lifts among the residue-mask reflections."""
from argparse import ArgumentParser
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"aligned59-audit.py"))
need = M["need"]
CASES = ((10174236628550514,41113506818575361), (81208970554139690,185211359443720960))


def main(path):
    data = json.loads(path.read_bytes())
    need(data["config"]==M["ALIGNED"]["config"](), "source pins")
    totals = data["rows"][1]["totals"]
    need(sum(v[-2] for v in totals)==4 and all(not v[-1] for v in totals), "terminal counts")
    mask = M["ALIGNED"]["Check"](59)
    for e,c in CASES:
        counts,lifts = M["direct"](mask,e,1)
        selected = []
        for block,f in lifts:
            stage = [0]*6
            mask.inspect(e,block,f,stage)
            if not stage[4]:
                continue
            need(block==c, "block")
            b = mask.star(e)
            g = mask.image(f,1)
            words = [(e,f,mask.all^e^f),(b,g,mask.all^b^g)]
            values = [[sum((mask.rot(x[i],lag)&x[(i+d)%3]).bit_count()
                           for x in words for i in range(3)) for d in range(3)] for lag in (1,2)]
            need(values==[[38,40,40],[34,42,42]], "first two lags")
            selected.append(f)
        need(len(selected)==counts[4]==2, "terminal lifts")
        print(e,c,sorted(selected),"lag 2",34,42,42)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    main(parser.parse_args().receipt)
