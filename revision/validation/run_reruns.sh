#!/bin/bash
# Validation reruns (30 Nov 2026). EXPLORATORY: exploratory scripts only, into a clean copy of the repository;
# the registered analysis is not run. Usage, from a fresh clone at release v0.4.0:
#   export BANC_DIR=... FLYWIRE_DIR=... MALE_DIR=...      # as for posthoc/ and revision/
#   bash revision/validation/run_reruns.sh /path/to/clean/copy
# then compare the outputs with compare_reruns.py. ASCII, no em dashes.
set -u
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
C=$1
cd "$C/exploratory" && for s in t0_floor t4a_frame_mismatch t8_population_code t8b_standing_bouts; do python3 $s.py; done
cd "$C/revision" && python3 r4_information.py
for d in banc flywire male; do for s in r1_finite_mixing r2r3_signed r5_silencing; do python3 $s.py $d 1 5; done; done
cd "$C/posthoc" && for d in banc male flywire; do python3 p1_sweep.py $d val 1 2 3 5 10; done
cd "$C/exploratory" && python3 t2_record_rounds.py
