#!/bin/sh
# run.sh <in.fasta> <out.afa> <threads>
set -e
d=$(cd "$(dirname "$0")" && pwd)
in=$1
out=$2
th=${3:-1}

if [ ! -x "$d/msa" ]; then
    sh "$d/build.sh"
fi

export OMP_NUM_THREADS="$th"
exec "$d/msa" "$in" "$out" "$th"
