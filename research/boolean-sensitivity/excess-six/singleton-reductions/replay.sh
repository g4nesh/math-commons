#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
umask 077
d=$(mktemp -d ./run.XXXXXXXX)
trap 'rm -f -- "$d/check" && rmdir -- "$d"' EXIT
test -s "logs/$1.log"
TMPDIR="$d" g++ -O3 -std=c++17 pentagon.cpp -o "$d/check"
python3 -IB rows.py "${1:0:1}" | "$d/check" "${1:1:1}" | diff -u "logs/$1.log" -
echo "Verified $1"
