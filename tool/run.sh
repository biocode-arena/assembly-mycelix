#!/usr/bin/env bash
# Mycelix: assemble <manifest.tsv> -> <out.fa> using <threads> CPU threads.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ "$#" -lt 3 ]; then
  echo "usage: run.sh <manifest.tsv> <out.fa> <threads>" >&2
  exit 2
fi
manifest="$1"; out="$2"; threads="$3"

bin="$here/bin/mycelix"
if [ ! -x "$bin" ]; then
  echo "mycelix binary missing; building" >&2
  bash "$here/build.sh" >&2
fi

exec "$bin" "$manifest" "$out" "$threads" ${MYCELIX_OPTS:-}
