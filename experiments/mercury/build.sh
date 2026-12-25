#!/bin/bash
# Build versions into bin/ (timing) and bin/check/ (with path digests).
#   ./build.sh [NAME...]     NAME = version[@grade][+opt]; default: the main set
cd "$(dirname "$0")" || exit 1
export PATH=$HOME/src/mercury/current/bin:$PATH
[ $# = 0 ] && set -- m1p@hlc.gc m1c@hlc.gc m1t@hlc.gc.tr m2@hlc.gc c2@hlc.gc
mkdir -p bin/check
[ -e bin/place.so ] && [ bin/place.so -nt src/c1/place.c ] || swipl-ld -shared -O2 -o bin/place.so src/c1/place.c || exit 1
one() { # name dir... grade digest
    local name=$1 v=${1%%[@+]*} grade=asm_fast.gc out=bin/$1 flags="-O4 --intermodule-optimization" dirs
    case $v in m1t) grade=asm_fast.gc.tr;; esac
    [[ $name == *@* ]] && { grade=${name#*@}; grade=${grade%%+*}; }
    [[ $name == *+* ]] && flags="$flags ${OPT:-}"
    case $v in m1*) dirs="src/m1 src/$v";; *) dirs="src/$v";; esac
    [ "$2" = check ] && { out=bin/check/$1; flags="$flags --trace-flag=digest --cflag -DC2_DIGEST"; }
    flags="$flags --cflag -I$PWD"
    local w=build/$2/$name; mkdir -p "$w"
    for d in src/common $dirs; do cp -u "$d"/*.m "$w"/; done
    ( cd "$w" && mmc --make --grade "$grade" --no-reorder-conj --no-reorder-disj $flags main > log 2>&1 ) \
        && cp "$w/main" "$out" && echo "built $out" || { echo "FAILED $w/log"; tail -40 "$w/log"; return 1; }
}
for n in "$@"; do one "$n" time && one "$n" check || exit 1; done
