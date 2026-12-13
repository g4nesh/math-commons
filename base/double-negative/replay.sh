#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
umask 077
case "${1:-}" in
 checks)
    for name in controls seven
    do
       python3 -IB "$name.py" | diff -u "$name.log" -
    done
    ;;
 main|mode8)
    tmp=$(mktemp -d ./scratch.XXXXXXXX)
    trap 'rm -f -- "$tmp/cycles" && rmdir -- "$tmp"' EXIT
    TMPDIR="$tmp" g++ -O3 -std=c++17 pentagon.cpp -o "$tmp/cycles"
    if [ "$1" = main ]; then jobs=(0 1 2 5 7 9 10 11); else jobs=(8); fi
    python3 -IB rows.py "${jobs[@]}" | "$tmp/cycles" | diff -u "$1.log" -
    ;;
 *) printf 'Choose checks, main or mode8\n'; exit 2;;
esac
printf 'Verified %s\n' "$1"
