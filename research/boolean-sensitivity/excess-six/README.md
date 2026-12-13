# Boolean sensitivity at excess six

These three computer-assisted arguments study a normalized Boolean gate with one input of weight two and sixteen inputs of weight one. The [first paper](signed-quartets/README.md#normalization-and-dependencies) gives the precise assumptions, including weighted degree at most six and the imported graph bounds.

The question here is which exceptional coefficients of the Walsh expansion can occur together. Fix two distinct exceptional quartets and one exceptional pair. The pair can have coefficient +1 or −2 in every row below.

| Quartet coefficients | Result under the stated assumptions |
| --- | --- |
| −1 and +2 | Both types of interaction graph complement are excluded. |
| −1 and −1, nonbipartite complement | The three arguments together exclude this case. |
| −1 and −1, bipartite complement | [Some ranges remain open.](signed-quartets/bipartite.md) |

The arguments are candidates for independent review. They leave the general excess-six question and the Boolean sensitivity problem open.

## Reading order

1. [Signed quartets](signed-quartets/README.md) excludes the mixed signs and reduces the two-negative case. In the nonbipartite branch, each negative quartet meets a selected pentagon in a single vertex.
2. [Singleton reductions](singleton-reductions/README.md) uses a further minimization rule to exclude four combinations of meeting positions and overlap. This leaves runs 31, 32 and 41.
3. [The final pentagon cases](follow-up/cycles/README.md) eliminate those three combinations. In run 32 two tables reach the last test. Each has room for at most five crossing edges, while a matching argument forces at least six.

The three directories preserve the original file contents from commits `c486a28`, `83f067a` and `d87c108`. Some notes retain their original private-draft labels and archive instructions. The [source excerpts](signed-quartets/sources/) document the upstream inputs. The replays use those results as assumptions. Some historical links in the excerpts refer to material outside this series. For links in the partial copy under `singleton-reductions/base/`, use the [full first paper](signed-quartets/README.md).

## Reproduce the checks

Use Bash, Python 3.11 or newer, GNU C++17, GNU diff and sha256sum. Keep assertions enabled. Run the commands below in this directory. The [manifest](SHA256SUMS) covers all 83 original files, including the reference logs. No ZIP archive, Git bundle or network access is required.

For a quick check, verify the files and run the controls.

```bash
set -euo pipefail
sha256sum --quiet -c SHA256SUMS
bash signed-quartets/replay.sh controls
bash signed-quartets/replay.sh checks
(cd singleton-reductions && python3 -IB controls.py | diff -u controls.log -)
bash follow-up/cycles/replay.sh controls
```

For the full calculation, also run these stages. Each compares its output with the corresponding log and stops on a difference.

```bash
set -euo pipefail
for stage in main mode8 d2 d3 single c-small c-minus c-three m0 m1 m13 m14 n0 n1 overlap t0 t1
do
    bash signed-quartets/replay.sh "$stage"
done
for stage in 33 40 60 61
do
    bash singleton-reductions/replay.sh "$stage"
done
for stage in 31 32 41
do
    bash follow-up/cycles/replay.sh "$stage"
done
```
