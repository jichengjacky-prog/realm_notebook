#!/usr/bin/env bash
set -euo pipefail
umask 027
directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
destination="$directory/librosetta_floyd.so"
if [[ $# -gt 1 || ($# -eq 1 && $1 != --if-needed) ]]; then
    echo "Usage: bash $0 [--if-needed]" >&2
    exit 2
fi
current_library() {
    [[ -r "$destination" && "$destination" -nt "$directory/floyd_warshall.cpp" && "$destination" -nt "$directory/build.sh" ]]
}
if [[ ${1:-} == --if-needed ]] && current_library; then
    exit 0
fi
# One build across concurrent slices/workers, followed by atomic publication.
exec 9>>"$directory/.build.lock"
if [[ -O "$directory/.build.lock" ]]; then
    chmod g+rw "$directory/.build.lock"
fi
flock -x 9
if [[ ${1:-} == --if-needed ]] && current_library; then
    exit 0
fi
staging=$(mktemp "$destination.XXXXXX")
trap 'rm -f -- "$staging"' EXIT
# A plain C ABI avoids Python-version and libstdc++ dependencies. Generic x86-64
# supports the Intel and AMD compute nodes; no host-specific instruction tuning.
"${CXX:-g++}" -std=c++11 -O3 -fPIC -shared -march=x86-64 -mtune=generic \
    -fno-fast-math -ffp-contract=off -fno-exceptions -fno-rtti -Wl,--as-needed \
    -Wall -Wextra -Werror "$directory/floyd_warshall.cpp" -o "$staging"
chmod 640 "$staging"
mv -f -- "$staging" "$destination"
printf 'Built %s\n' "$destination"
