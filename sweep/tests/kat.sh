#!/bin/sh
# Known-answer test for cfsweep's collision enumerator (about 3 s, runs no searches).
# q4i counts match the earlier one-off glider-bait sweep (same 71 canonical collisions).
cd "$(dirname "$0")" || exit 1
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
LIFE_MAP=MAPARYXfhZofugWaH7oaIDogBZofuhogOiAaIDogIAAgAAWaH7oaIDogGiA6ICAAIAAaIDogIAAgACAAIAAAAAAAA
fail=0
check() {  # rule, axis args, expected "n n ..." counts
  printf 'rule %s\npat bo$o$3o! 1 -5\nbait {B}\n' "$1" > "$T/t.in"
  printf 'template t.in\nout runs\naxis B collide %s\n' "$2" > "$T/s.sweep"
  got=$(python3 ../cfsweep.py "$T/s.sweep" --list | sed -n 's/.*: \([0-9]*\) distinct.*/\1/p' | tr '\n' ' ' | sed 's/ $//')
  if [ "$got" = "$3" ]; then echo "ok   $1 | $2 | $got"; else echo "FAIL $1 | $2 | got '$got', want '$3'"; fail=1; fi
}
check B3/S23-q4i "pat with block beehive loaf boat" "6 13 27 25"
check B3/S23 "pat with block beehive" "6 13"
check "$LIFE_MAP" "pat with block beehive" "6 13"
check B3/S23 "pat with block beehive dedup shift" "12 26"
check B3/S23 "blinker@0,0 with block" "9"
check B3/S23 "block@0,0 with blinker" "9"
exit $fail
