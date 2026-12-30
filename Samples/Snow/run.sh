#!/usr/bin/env bash
# Build the sample on the first run, update it on subsequent launches.
set -euo pipefail
sample="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
build="${SNOW_BUILD_DIR:-$sample/../../build/snow}"
if [[ ! -f "$build/CMakeCache.txt" ]]; then
    cmake -S "$sample" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release
elif ! grep -Fxq "CMAKE_HOME_DIRECTORY:INTERNAL=$sample" "$build/CMakeCache.txt"; then
    echo "SNOW_BUILD_DIR must point to a dedicated Samples/Snow build directory. Check $build" >&2
    exit 1
fi
cmake --build "$build" --target Snow --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-4}"
exec "$build/Snow" "$@"
