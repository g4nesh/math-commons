# Period-59 publication checkpoint

The [partial receipt](period59-progress.json.gz) records two ongoing
checks. Replay it with the two commands below.

~~~sh
python3 -IB one-split-six-59-through15.py
python3 -IB period59-progress.py
~~~

* **Fixed rows.** In addition to the 96 cuts through split 15, the
  incremental receipt supplies 23 verified cuts. The two groups added
  3,381 and 2,801 first-prime masks. None passed the second prime. The
  sole untested case at this checkpoint is group 59-1-0, split 18,
  slice 1 of the zero-based slices 0, 1 and 2. It has half sizes 9 and
  10 and omits zero. The [final receipt](one-split-six-physical59.md) subsequently closed the last cut.
* **Four changes.** The single-site solver matched 477 of the 520 new
  [production trees](four-frontier-mod4.json) and 911 of their 1,068
  leaves. The checker binds each saved marker to the tree and executable
  digest and checks the counters. The remaining 43 trees are outside
  this partial replay. The [completed replay](four-frontier-mod4-59-replay.md) subsequently verified all 520 trees.

## Preparing the weight-17 work

The [screen](asymmetric59-weight17.py) and [worker](asymmetric59-run17.py)
use the [26 asymmetric shapes](primitive-zero-extended18.md). At this
checkpoint one packet per shape has passed the common-count and nonzero
norm-source checks. The pilot checks alone exclude no shapes. The [full
search](asymmetric59-weight17.md#completed-shapes) subsequently excluded all 26.
The commands below generate the full screen and run a first orbit with
the existing phase solver. Rerun the worker on the same directory to
resume. Use the same shard count for all workers sharing a directory.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt primitive-distance-audit.cpp -o "$D/catalog"
"$D/catalog" --orbit59 > "$D/c59"
python3 -IB asymmetric59-weight17.py "$D/c59" "$D/tasks"
c++ -O3 -std=c++17 -mpopcnt -mpclmul asymmetric59-lift.cpp -o "$D/phase"
python3 -IB asymmetric59-controls.py "$D/phase"
python3 -IB asymmetric59-run17.py "$D/tasks" --orbits 0 --run "$D/phase"
python3 -IB asymmetric59-run17.py "$D/tasks" --orbits 0 --verify "$D/orbit-0.json"
~~~
