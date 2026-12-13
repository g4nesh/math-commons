#!/usr/bin/env bash
set -euo pipefail
umask 077
cd -- "$(dirname -- "$0")"
stage=${1:-}
case "$stage" in
    checks|main|mode8) exec bash double-negative/replay.sh "$stage" ;;
esac
tmp=$(mktemp -d ./replay.XXXXXXXX)
trap 'rm -f -- "$tmp/check" && rmdir -- "$tmp"' EXIT
compile() {
    TMPDIR="$tmp" g++ -O3 -std=c++17 "$1" -o "$tmp/check"
}
cycle() {
    python3 -IB mixed/rows.py "$1" "$2" | "$tmp/check" "$2" | diff -u "logs/c${1}_${2}.log" -
}
case "$stage" in
    controls)
        (cd sources && tail -n +2 ../double-negative/SOURCE | sha256sum --quiet -c -)
        python3 -IB controls.py | diff -u logs/controls.log -
        compile controls.cpp
        "$tmp/check" | diff -u logs/triangles.log -
        ;;
    d2|d3|single)
        compile double-negative/pentagon.cpp
        case "$stage" in
            single) modes=(3); overlap=3 ;;
            d2|d3) modes=(4 6); overlap=${stage#d} ;;
        esac
        python3 -IB double-negative/rows.py "${modes[@]}" | "$tmp/check" "$overlap" | diff -u "logs/$stage.log" -
        ;;
    c-small|c-minus|c-three)
        compile mixed/pentagon.cpp
        case "$stage" in
            c-small)
                cycle 0 -1
                cycle 0 0
                for edge in -1 0 1 3; do cycle 2 "$edge"; done
                cycle 1 2
                cycle 1 0
                ;;
            c-minus) cycle 1 -1 ;;
            c-three) cycle 1 3 ;;
        esac
        ;;
    m0|m1|m13|m14|n0|n1|t0|t1|overlap)
        compile bipartite.cpp
        case "$stage" in
            m0) set -- 0 -2 4 0 0 ;;
            m1) set -- 1 -2 2 0 0 ;;
            m13) set -- 1 3 3 0 0 ;;
            m14) set -- 1 4 4 0 0 ;;
            n0) set -- 0 -2 2 1 0 ;;
            n1) set -- 1 -2 1 1 0 ;;
            overlap) set -- 1 2 2 1 1 ;;
            t0) set -- 0 3 5 1 2 ;;
            t1) set -- 1 2 5 1 2 ;;
        esac
        "$tmp/check" "$@" | diff -u "logs/$stage.log" -
        ;;
    *) printf 'Run one of the stages listed in README.md\n' >&2; exit 2 ;;
esac
printf 'Verified %s\n' "$stage"
