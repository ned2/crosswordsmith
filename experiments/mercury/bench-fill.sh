#!/bin/bash
# Time the fill search and check that every version gives the same fills and node counts.
#   ./bench-fill.sh OUT.txt [REPS]     milliseconds, median of REPS runs in one process
cd "$(dirname "$0")" || exit 1
out=$1 reps=${2:-21} core=${CORE:-2} w=build/fill
mkdir -p $w; : > "$out"
grids=(); for g in 04a 05a 09a 11a 13a 15a 17a 21a; do grids+=("fill_grid_$g.json"); done
for d in enable1 enable_10k; do                 # fills; proofs that no fill exists
    swipl prolog/fill_p0.pl export dict/$d.txt "${grids[@]}" > $w/$d.in
    taskset -c $core swipl    prolog/fill_p0.pl run dict/$d.txt 1 "${grids[@]}" > $w/P0-once 2>/dev/null
    taskset -c $core swipl    prolog/fill_p0.pl run dict/$d.txt "$reps" "${grids[@]}" > $w/P0 2>/dev/null
    taskset -c $core swipl -O prolog/fill_p0.pl run dict/$d.txt "$reps" "${grids[@]}" > $w/P0-O 2>/dev/null
    for v in fill_m fill_c; do taskset -c $core bin/$v $w/$d.in "$reps" > $w/$v; done
    for v in P0-once P0-O fill_m fill_c; do
        cmp -s <(cut -d' ' -f1,3- $w/P0) <(cut -d' ' -f1,3- $w/$v) || echo "$d: $v gives different answers" | tee -a "$out"
    done
    { echo "$d outcome nodes P0-once P0 P0-O fill_m fill_c"
      paste -d' ' <(cut -d' ' -f1,3,4 $w/P0) <(cut -d' ' -f2 $w/P0-once) <(cut -d' ' -f2 $w/P0) <(cut -d' ' -f2 $w/P0-O) <(cut -d' ' -f2 $w/fill_m) <(cut -d' ' -f2 $w/fill_c); echo; } >> "$out"
done
column -t "$out"
