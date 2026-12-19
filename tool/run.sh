#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ ! -x "$here/loomfin" ]]; then "$here/build.sh"; fi
export MALLOC_ARENA_MAX=4
exec "$here/loomfin" "$@"
