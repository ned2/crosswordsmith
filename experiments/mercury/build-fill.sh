#!/bin/bash
# The fill search in Mercury (src/fill/fill.m), in two versions: masks as Mercury arrays
# (bin/fill_m) and masks in C (bin/fill_c). Extra C compiler flags: CFLAGS="..."
cd "$(dirname "$0")" || exit 1
export PATH=$HOME/src/mercury/current/bin:$PATH
mkdir -p bin
for v in ${*:-fill_m fill_c}; do
    w=build/time/$v; rm -rf $w; mkdir -p $w; cp src/fill/fill.m src/$v/masks.m src/common/base.m src/m1/pairs.m $w/
    flags=(); for f in $CFLAGS; do flags+=(--cflag "$f"); done
    ( cd $w && mmc --make --grade hlc.gc --no-reorder-conj --no-reorder-disj -O4 --intermodule-optimization "${flags[@]}" fill > log 2>&1 ) &&
        cp $w/fill bin/$v && echo "built bin/$v" || { grep -v ^Making $w/log | head -30; exit 1; }
done
