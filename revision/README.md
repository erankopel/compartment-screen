# revision/

EXPLORATORY. Written on 29 and 30 Nov 2026 for the revised version of the paper (arXiv:2611.23320v2), after
the review of the first version. Nothing here was registered. The registered analysis of 14 Nov 2026 is
not rerun; prereg/ and results/ are not touched; hemibrain is not opened. ASCII, no em dashes.

| script | analysis | question | output |
|---|---|---|---|
| r_common.py | shared helpers: loader of posthoc/load3.py (registered names-only sets, frozen screen_lib), predicted transmitters per node, conditioned walk, distance curves, departure from normality | | |
| r1_finite_mixing.py | A1: finite-time mixing of the walk conditioned to stay in each set (total variation distance from the stationary distribution of the conditioned walk, nu_i proportional to l_i h_i; quarter-mixing time) against the spectral relaxation time of criterion C2; departure from normality (Henrici) | does the result depend on the spectral relaxation time (paper, Sect. 5 and 7.4) | results/r1_finite_mixing_<data>.json, .log |
| r2r3_signed.py | A2: walk restricted to edges from cholinergic neurons. A3: signed linear rate model x(t+1) = x(t) diag(s) P, slowest mode of each set | does the result depend on ignoring the sign of connections (paper, Sect. 7.4) | results/r2r3_signed_<data>.json, .log |
| r4_information.py | A4: hold time of the heading label as mutual information between initial and later heading, from the published-data fits of exploratory/T8 | how much information the label keeps, rather than how many positions (paper, Sect. 3) | results/r4_information.json, .log |
| r5_silencing.py | A8: in silico silencing of each family of the EB set (a walker that steps onto a silenced neuron is lost), against random removal of the same number of EB neurons (10 seeded draws); composition of the EB set by family and predicted transmitter | the perturbation prediction of the paper | results/r5_silencing_<data>.json, .log |

Run (two BLAS threads, about 7 GB of memory, one data set at a time; about 2 to 6 minutes per call):

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
    export BANC_DIR=... FLYWIRE_DIR=... MALE_DIR=...      # as for posthoc/
    for d in banc flywire male; do python3 r1_finite_mixing.py $d 1 5; python3 r2r3_signed.py $d 1 5; python3 r5_silencing.py $d 1 5; done
    python3 r4_information.py

## Results in brief (numbers from the result files)

A1. Stay time over quarter-mixing time (worst case over starting neurons; all starts for sets up to 1,600
neurons, else 400 seeded starts), all connections: EB 1.06 (BANC), 1.33 (male), 1.71 (FlyWire); CX 0.51, 0.74,
0.86; MB 0.21, 0.15, 0.25; AL 0.19, 0.15, 0.16. The order of the sets is the same as with the relaxation-based
ratio of C2, and EB is the only set above 1 in every animal; the BANC margin is small. Every conditioned matrix
is far from normal (scaled departure 0.75 to 0.99), so the spectral relaxation time alone is not a safe guide.

A2. Excitatory-only walk: EB keeps a ratio of 1.70 to 2.87 and a Dobrushin coefficient at 8 steps of 0.07 to
0.16 in all three animals at thresholds 1 and 5, including BANC at 5 synapses; CX, MB and AL fail at least one
of the two. This agrees with the post hoc finding that the BANC weakening sits in the connections of the
(GABAergic) ring neurons.

A3. Signed linear model (scheme S1): the slowest mode of the EB set is an alternating, inhibition-driven mode
(leading eigenvalue -0.66 to -0.94). Activity persists longer in EB than in MB and AL in the male (3.0 steps
against 2.2 and 2.0) and in FlyWire (3.1 against 1.1 and 1.3), and about as long as in MB in BANC (4.8 and
4.8); CX shares the slow mode of EB. With all connections, in every set and animal the internal relaxation is
slower than the persistence, so under linear signed dynamics no set meets the compartment indicator; scheme S2
changes none of these verdicts. At 5 synapses the only exception is the BANC mushroom-body set (ratio 2.86),
which has shrunk to 2,147 neurons and whose leading mode sits on a small near-closed part, as in the
registered statistics at that threshold (not comparable). A linear model cannot hold an activity bump; the result marks a limit of the
indicator, not a test of the ring attractor.

A4. As mutual information, the heading label carries less than the count of distinguishable positions
suggested. Pooled bound (an upper bound on diffusion, perfect readout at restart): 2 bits for 1.7 s, 1 bit for
6.7 s, 0.5 bit for 13.7 s. Fit to the 445 single bouts: about 1.7 bits at the start of a bout (limited by the
spread at restart and the share of unrelated restarts), 1 bit after 10.7 s (6.3 to 26.2 s across the bootstrap
interval of D), 0.5 bit after 34.7 s. The count-based hold time of 7.2 s for four positions carries 0.95 bits.

A8. In silico silencing (all connections; ratio t_stay/t_relax, with the range over 10 random removals of the
same number of EB neurons in brackets). EL and ExR neurons (31 or 32 neurons): male 0.18 [1.15 to 1.50],
FlyWire 0.17 [1.43 to 2.44], BANC 0.49 [0.78 to 1.01]; stays/t_quarter 0.13, 0.13, 0.28; internal relaxation
grows from 4 to 7 steps to 11 to 21. EPG: male 0.71 [0.91 to 1.40], FlyWire 0.89 [1.13 to 2.01], BANC 0.85
[0.60 to 0.93]. Ring neurons (ER): male 0.33 [0.31 to 0.63], FlyWire 0.45 [0.37 to 0.67], BANC 1.38 [0.20 to
0.40]. Visual input (TuBu, MeTu2, AOTU046, TuTuB): male 1.87, FlyWire 2.72, BANC 1.36 (intact 1.92, 2.80,
1.40). At 5 synapses EL and ExR: male 0.05 [0.95 to 1.33], FlyWire 0.17 [1.21 to 1.94]. In the male and in
BANC, 24 of the 32 EL and ExR neurons are predicted aminergic; in BANC all 267 EB neurons predicted GABAergic
are ring neurons.
