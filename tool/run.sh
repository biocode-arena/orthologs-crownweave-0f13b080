#!/bin/sh
set -eu
if [ "$#" -ne 3 ]; then
    echo "usage: run.sh <proteomes.tar> <out.tsv> <threads>" >&2
    exit 1
fi
dir=$(dirname "$0")
if [ ! -x "$dir/crown" ]; then
    "$dir/build.sh"
fi
export OMP_WAIT_POLICY=PASSIVE
exec "$dir/crown" "$@"
