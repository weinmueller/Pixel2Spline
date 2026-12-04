#!/usr/bin/env bash
# Usage: pixel-to-curves.sh <image> [output.xml] [extra pixel2spline options...]
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
bin="$root/build/pixel2spline"

if [[ $# -lt 1 || "$1" == -h || "$1" == --help ]]; then
    echo "Usage: $(basename "$0") <image> [output.xml] [pixel2spline options]" >&2
    [[ $# -ge 1 && -x "$bin" ]] && "$bin" --help >&2
    exit 2
fi

input="$1"; shift
[[ -f "$input" ]] || { echo "Error: image '$input' not found" >&2; exit 1; }

output="${input%.*}.xml"
if [[ $# -gt 0 && "$1" != -* ]]; then output="$1"; shift; fi
output="${output%.xml}"

if [[ ! -x "$bin" ]]; then
    if [[ ! -f "$root/build/CMakeCache.txt" ]]; then
        [[ -n "${GISMO_DIR:-}" ]] || { echo "Error: build/ not configured; set GISMO_DIR=/path/to/gismo/build" >&2; exit 1; }
        cmake -S "$root" -B "$root/build" -Dgismo_DIR="$GISMO_DIR" -DCMAKE_BUILD_TYPE=Release >/dev/null
    fi
    cmake --build "$root/build" >/dev/null
fi

"$bin" -i "$input" -o "$output" "$@"
