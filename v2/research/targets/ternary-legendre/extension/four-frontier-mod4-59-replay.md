# Single-site replay of the last 520 period-59 templates

The [replay summary](four-frontier-mod4-59-replay.json) covers the 520 rows added to the period-59 [production receipt](four-frontier-mod4.json) from baseline `df3c1c19` to `0c507f0b`. The single-site solver reproduced all nine counters on all 1,068 terminal leaves. The partition masks and all three children at each pinned subdivision were taken from the production trees. No leaf yielded a modulo-four join. This replays the final additive-search stage of the [four-edit exclusion](four-frontier-coverage.md).

The summary's row digest covers a JSON array of the 520 added rows ordered by the tuple `(p,shape,phase)`, using string order for shape and phase. Each row includes its entire tree. Keys are sorted recursively. The serialization uses ASCII without whitespace or a final newline. The executable digest identifies the binary used on Cloud. The reproducible check on another build is equality of the integer counters at every leaf.

From this directory, the following command replays precisely the added rows. It first checks that the earlier rows agree and that the input and source digests match the summary.

```sh
set -eu
D=$(mktemp -d)
git show 'df3c1c19f1618fc4ca46cda5b1aedba74c3de547:v2/research/targets/ternary-legendre/extension/four-frontier-mod4.json' > "$D/base.json"
git show '0c507f0ba430cf94fe2928a6740cdfd886444b71:v2/research/targets/ternary-legendre/extension/four-frontier-mod4.json' > "$D/production.json"
c++ -O3 -std=c++17 -Wall -Wextra -pedantic four-frontier-mod4.cpp -o "$D/plain"
python3 -IB - "$D" <<'PY'
import hashlib
import json
import runpy
import sys
from pathlib import Path

work = Path(sys.argv[1])
summary = json.loads(Path("four-frontier-mod4-59-replay.json").read_text())
def digest(value):
    return hashlib.sha256(value).hexdigest()
def rows(path):
    records = json.loads(path.read_bytes())["rows"]
    keyed = {(r["p"],r["shape"],r["phase"]): r for r in records}
    assert len(keyed) == len(records)
    return keyed

for name, expected in summary["sources_sha256"].items():
    assert digest(Path(name).read_bytes()) == expected
assert digest((work/"production.json").read_bytes()) == summary["production_receipt_sha256"]
before, after = rows(work/"base.json"), rows(work/"production.json")
assert all(after[key] == row for key,row in before.items())
added = [after[key] for key in sorted(after.keys() - before.keys())]
encoded = json.dumps(added,sort_keys=True,separators=(",",":")).encode("ascii")
assert digest(encoded) == summary["new_rows_sha256"] and len(added) == 520
verify = runpy.run_path("four-frontier-mod4.py")["verify_tree"]
for row in added:
    assert verify(row["p"],row["shape"],row["phase"],row["tree"],(),work/"plain") == (0,0,0)
print("520 trees reproduced with the single-site solver")
PY
```
