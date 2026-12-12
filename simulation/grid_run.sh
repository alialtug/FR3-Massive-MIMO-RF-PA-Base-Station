#!/bin/bash
run() { python3 ant_eval1.py $1 $2 $3 1.524 1.524 > grid_$1_$2_$3.txt 2>&1; }
for a in 3.2 3.6; do
  run 8.6 9.0 $a & run 9.4 9.0 $a; wait
  run 8.6 9.6 $a & run 9.0 9.6 $a; wait
  run 9.4 9.6 $a & run 9.0 9.0 $a; wait
done
