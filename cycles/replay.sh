#!/usr/bin/env bash
set -euo pipefail
umask 077
cd -- "$(dirname -- "$0")"
case "$1" in
    controls) python3 -IB controls.py | diff -u controls.log - ;;
    31|32|41)
        d=$(mktemp -d ./replay.XXXXXXXX)
        trap 'rm -f -- "$d/verify" && rmdir -- "$d"' EXIT
        TMPDIR="$d" g++ -std=c++17 -O3 pentagon.cpp -o "$d/verify"
        python3 -IB rows.py "${1:0:1}" | "$d/verify" "${1:1:1}" | diff -u "$1.log" -
        ;;
    *) exit 2 ;;
esac
echo "Verified $1"
