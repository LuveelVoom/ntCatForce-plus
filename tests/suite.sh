#!/bin/bash
# usage: suite.sh <binary> <label> ; per-test clean dirs, dedup off + solution list for exact comparison
# Prints one line per test and then compares the solution counts and md5s with tests/base.txt (the number
# of output rows before the slash can vary by a few between multi-threaded runs, so it isn't compared).
# Results go to $OUT_DIR (default: /tmp).
BIN=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); S=$(cd "$(dirname "$0")" && pwd); OUT=${OUT_DIR:-/tmp}/catforce_res_$2; rm -rf "$OUT"; mkdir -p "$OUT"
now(){ perl -MTime::HiRes=time -e 'printf "%.3f", time'; }
if command -v timeout >/dev/null; then TO="timeout 280"; elif command -v gtimeout >/dev/null; then TO="gtimeout 280"; else TO=""; fi
{
for f in intb conway baitA quad sym ex_orfilter ex_match ex_phase-changing-blinker ex_p34 layout layout-whole b2n auto group group2 goal goal-trivial blinker-phase match-oriented match-oriented0 junk-ignore ship-dedup ship-escape ship-osc goal-early goal-step match-step goal-list match-list; do
  d=$OUT/$f; mkdir -p "$d"; cp "$S/$f.in" "$d/"; [ -f "$S/$f.rle" ] && cp "$S/$f.rle" "$d/"; cd "$d"; printf "keep-duplicates yes\noutput-list list.txt\n" >> $f.in
  s=$(now); if [ -n "$TO" ]; then $TO "$BIN" $f.in > log.txt 2>&1; else "$BIN" $f.in --max-time 280 > log.txt 2>&1; fi; e=$(now)
  printf "%-26s %6.1fs %-30s %s\n" $f $(echo "$e - $s" | bc) "$(grep '^results' log.txt | tail -1 | cut -d, -f1)" "$(grep -v '^#' list.txt 2>/dev/null | sed 's/^[0-9]*: //' | sort | md5sum | cut -c1-10)"
done
# with duplicate removal on (the loop above turns it off): ship-dedup keeps 2 of 16
d=$OUT/ship-dedup-on; mkdir -p "$d"; cp "$S/ship-dedup.in" "$d/"; cd "$d"; "$BIN" ship-dedup.in --max-time 60 > log.txt 2>&1
printf "%-26s %6s  %s\n" ship-dedup-on - "$(grep '^results' log.txt | tail -1 | cut -d, -f1)"
d=$OUT/ship-escape-on; mkdir -p "$d"; cp "$S/ship-escape.in" "$d/"; cd "$d"; "$BIN" ship-escape.in --max-time 60 > log.txt 2>&1
printf "%-26s %6s  %s\n" ship-escape-on - "$(grep '^results' log.txt | tail -1 | cut -d, -f1)"
d=$OUT/ship-osc-on; mkdir -p "$d"; cp "$S/ship-osc.in" "$d/"; cd "$d"; "$BIN" ship-osc.in --max-time 60 > log.txt 2>&1
printf "%-26s %6s  %s\n" ship-osc-on - "$(grep '^results' log.txt | tail -1 | cut -d, -f1)"
# complete-hasslers ("results/completed+emitting+clean returns"): hassler = ex_match, a p196 and a return whose copies
# overlap; hassler-p30 = queen bee shuttle; hassler-emit = Gosper gun pair, one block of each left to the search
for f in hassler hassler-p30 hassler-emit; do
  d=$OUT/$f-on; mkdir -p "$d"; cp "$S/$f.in" "$d/"; cd "$d"; "$BIN" $f.in --max-time 60 > log.txt 2>&1
  printf "%-26s %6s  %s\n" $f-on - "hasslers: $(grep '^results' log.txt | tail -1 | cut -d, -f1 | sed 's/.*\///')/$(grep '^Hasslers' log.txt | sed -E 's/Hasslers: ([0-9]+) completed, ([0-9]+) completed but emitting, ([0-9]+) clean.*/\1+\2+\3/')"
done
} | tee "$OUT/summary.txt"
if diff <(awk '{n = split($4, r, "/"); print $1, r[n], $5}' "$S/base.txt") <(awk '{n = split($4, r, "/"); print $1, r[n], $5}' "$OUT/summary.txt") >/dev/null; then echo "all match tests/base.txt"
else echo "DIFFERS from tests/base.txt:"; diff <(awk '{n = split($4, r, "/"); print $1, r[n], $5}' "$S/base.txt") <(awk '{n = split($4, r, "/"); print $1, r[n], $5}' "$OUT/summary.txt"); exit 1; fi
