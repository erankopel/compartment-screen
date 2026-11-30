# Validation report (30 Nov 2026)

EXPLORATORY. Nothing here reruns the registered analysis; prereg/ and results/ are unchanged. ASCII, no em dashes.

## Registered files

- results/results_banc.json sha256 5ffee1df970754889e7f7309b56cf91e9a699d5b4b2fc8a01ec2d0e59210f364 (equal to the archived file)
- results/run.log sha256 da439f405715f48026c098a439d9d5952a9e034bfe165d71fec9c3cb2691479d

## Reruns from a clean copy of release v0.3.0 plus revision/ (run_all.sh)

| Output | Result | sha256 rerun (16) | sha256 archived (16) |
|---|---|---|---|
| exploratory/results/t0_floor.json | identical | 8be357c565d1286c | 8be357c565d1286c |
| exploratory/results/t4a_frame_mismatch.json | identical | fbc438713be051e3 | fbc438713be051e3 |
| exploratory/results/t2_record_rounds.json | identical | f4fb5a6d533043da | f4fb5a6d533043da |
| exploratory/results/t2_record_rounds.log | identical | 405c5512a68a46b8 | 405c5512a68a46b8 |
| exploratory/results/t8_population_code.json | identical | 283e098efe9a5227 | 283e098efe9a5227 |
| exploratory/results/t8_population_code.log | identical | 7612575e49b132d8 | 7612575e49b132d8 |
| exploratory/results/t8b_standing_bouts.json | identical | 50e56858d856f8dc | 50e56858d856f8dc |
| exploratory/results/t8b_standing_bouts.log | identical | bc75c34062bb6f78 | bc75c34062bb6f78 |
| revision/results/r4_information.json | identical | 5dbd52a1226b44db | 5dbd52a1226b44db |
| revision/results/r4_information.log | identical | b59dee1880601ae5 | b59dee1880601ae5 |
| revision/results/r1_finite_mixing_banc.json | identical | bdc043dfd67a1f92 | bdc043dfd67a1f92 |
| revision/results/r1_finite_mixing_banc.log | same text apart from run times | d510fbfebed4aa4e | 4f9b9e8d40fc7bac |
| revision/results/r2r3_signed_banc.json | identical | 856e5b1d70e15aea | 856e5b1d70e15aea |
| revision/results/r2r3_signed_banc.log | same text apart from run times | 5fcdf809ddd3a25f | 2080affe847d58d8 |
| revision/results/r5_silencing_banc.json | identical | 33feae8e955454a2 | 33feae8e955454a2 |
| revision/results/r5_silencing_banc.log | same text apart from run times | b2efa6beeda50b11 | f4547a4d5a9e0adf |
| revision/results/r1_finite_mixing_flywire.json | identical | 65126c20ff0b75bc | 65126c20ff0b75bc |
| revision/results/r1_finite_mixing_flywire.log | same text apart from run times | 615c2cf1e10c5d14 | dee6b54b312cca1c |
| revision/results/r2r3_signed_flywire.json | identical | b287327758ff6c4a | b287327758ff6c4a |
| revision/results/r2r3_signed_flywire.log | same text apart from run times | 97835d7f43b8e67c | 80c68c30c754d4f9 |
| revision/results/r5_silencing_flywire.json | identical | bdc94ac51987f77f | bdc94ac51987f77f |
| revision/results/r5_silencing_flywire.log | same text apart from run times | e6a66d8068bea7c9 | 7ec15fe18b678b85 |
| revision/results/r1_finite_mixing_male.json | identical | 41a731456a317efb | 41a731456a317efb |
| revision/results/r1_finite_mixing_male.log | same text apart from run times | 0e8fdb91a0c17966 | da514b0e1e170360 |
| revision/results/r2r3_signed_male.json | identical | 2adc55a3d9a381f6 | 2adc55a3d9a381f6 |
| revision/results/r2r3_signed_male.log | same text apart from run times | 56e1d8cd800643d4 | face4306388b486a |
| revision/results/r5_silencing_male.json | identical | 949e3fc0d32890de | 949e3fc0d32890de |
| revision/results/r5_silencing_male.log | same text apart from run times | 7298536bd4f55b00 | 9bdf6c48b7b82e9f |


Threshold sweep (posthoc/p1_sweep.py, thresholds 1 2 3 5 10, tag val): largest relative difference from the archived values:

- banc: not rerun
- male: not rerun
- flywire: not rerun

## Independent recomputation (independent_recompute.py, output independent_banc.json)

| Set | Statistic | Registered | Independent |
|---|---|---|---|
| EB | lost per step | 0.133304 | 0.133304 |
| EB | t_stay/t_relax | 1.395787 | 1.395787 |
| CX | lost per step | 0.165975 | 0.165975 |
| CX | t_stay/t_relax | 0.785568 | 0.785568 |
| MB | lost per step | 0.311088 | 0.311088 |
| MB | t_stay/t_relax | 0.354663 | 0.354663 |
| AL | lost per step | 0.422524 | 0.422524 |
| AL | t_stay/t_relax | 0.190297 | 0.190297 |
| EB | Dobrushin coefficient, 4 steps | 0.753172 | 0.753172 |
| EB | Dobrushin coefficient, 8 steps | 0.413275 | 0.413275 |
| EB | Dobrushin coefficient, 16 steps | 0.121525 | 0.121525 |

Largest relative difference 5.9e-11. C4 (exit channel) and C5 (reach ratio) not recomputed independently.

## Numbers in the manuscript (check_numbers.py): 48 of 48 found

| File | Item | Expected string | Source | Found |
|---|---|---|---|---|
| sec1_4.tex | pooled bound, time to 1.5 bits | `3.4~s` | r4_information.json | yes |
| sec1_4.tex | pooled bound, time to 1.0 bits | `6.7~s` | r4_information.json | yes |
| sec1_4.tex | pooled bound, time to 0.5 bits | `13.7~s` | r4_information.json | yes |
| sec1_4.tex | fit, time to 1.5 bits | `1.8~s` | r4_information.json | yes |
| sec1_4.tex | fit range, 1.5 bits | `1.1 to 4.3~s` | r4_information.json | yes |
| sec1_4.tex | fit, time to 1.0 bits | `10.7~s` | r4_information.json | yes |
| sec1_4.tex | fit range, 1.0 bits | `6.3 to 26.2~s` | r4_information.json | yes |
| sec1_4.tex | fit, time to 0.5 bits | `34.7~s` | r4_information.json | yes |
| sec1_4.tex | fit range, 0.5 bits | `20.5 to 84.6~s` | r4_information.json | yes |
| sec1_4.tex | fit, information at start of hold | `1.7 bits` | r4_information.json | yes |
| appendix.tex | count-based 7.2 s carries | `0.95 bits` | r4_information.json | yes |
| sec5_7.tex | C1 EB | `0.133 (MB 0.311, AL 0.423)` | results_banc.json | yes |
| sec5_7.tex | C2 EB | `1.396 (MB 0.35, AL 0.19)` | results_banc.json | yes |
| sec5_7.tex | C3 | `0.413` | results_banc.json | yes |
| sec5_7.tex | C4 mean | `0.307 (MB 0.582)` | results_banc.json | yes |
| sec5_7.tex | C4 share | `87\%` | results_banc.json | yes |
| sec5_7.tex | giant component | `144,122` | results_banc.json | yes |
| sec5_7.tex | EB in component | `589 of the 595` | results_banc.json | yes |
| sec5_7.tex | threshold 1 row | `1 & 1.40, 1.92, 2.80 & 0.41, 0.25, 0.21 \\` | posthoc/results/p1_sweep_*.json | yes |
| sec5_7.tex | threshold 2 row | `2 & 1.27, 1.89, 2.82 & 0.57, 0.28, 0.24 \\` | posthoc/results/p1_sweep_*.json | yes |
| sec5_7.tex | threshold 3 row | `3 & 1.10, 1.82, 2.74 & 0.69, 0.32, 0.28 \\` | posthoc/results/p1_sweep_*.json | yes |
| sec5_7.tex | threshold 5 row | `5 & 0.84, 1.70, 2.49 & 0.90, 0.36, 0.38 \\` | posthoc/results/p1_sweep_*.json | yes |
| sec5_7.tex | threshold 10 row | `10 & 0.65, 1.49, 2.23 & 1.00, 0.57, 0.61 \\` | posthoc/results/p1_sweep_*.json | yes |
| sec8.tex | silencing male ratio | `0.18` | r5_silencing | yes |
| sec8.tex | silencing male random range | `1.15 to 1.50` | r5_silencing | yes |
| sec8.tex | silencing male finite-time | `0.13` | r5_silencing | yes |
| sec8.tex | silencing FlyWire ratio | `0.17` | r5_silencing | yes |
| sec8.tex | silencing FlyWire random range | `1.43 to 2.44` | r5_silencing | yes |
| sec8.tex | silencing FlyWire finite-time | `0.13` | r5_silencing | yes |
| sec8.tex | silencing BANC ratio | `0.49` | r5_silencing | yes |
| sec8.tex | silencing BANC random range | `0.78 to 1.01` | r5_silencing | yes |
| sec8.tex | silencing BANC finite-time | `0.28` | r5_silencing | yes |
| sec5_7.tex | Table 6 block a EB | `1.40 0.84 1.92 1.70 2.80 2.49` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block a CX | `0.79 0.36 1.37 1.82 1.65 2.44` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block a MB | `0.35 2.86 0.21 0.44 0.40 0.64` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block a AL | `0.19 0.40 0.20 0.19 0.14 0.12` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block b EB | `1.06 0.65 1.33 1.13 1.71 1.62` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block b CX | `0.51 0.21 0.74 0.70 0.86 0.87` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block b MB | `0.21 1.14 0.15 0.25 0.25 0.23` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block b AL | `0.19 0.26 0.15 0.14 0.16 0.13` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block c EB | `2.34 2.87 1.70 2.11 2.42 2.87` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block c CX | `2.87 0.59 0.03 0.10 1.13 0.81` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block c MB | `0.12 0.00 0.05 0.82 0.10 0.06` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block c AL | `0.17 0.42 0.16 0.16 0.42 0.41` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block d EB | `0.09 0.14 0.15 0.16 0.09 0.07` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block d CX | `0.90 1.00 0.98 0.98 0.50 0.83` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block d MB | `0.99 0.98 1.00 1.00 0.76 0.51` | r1, r2r3 | yes |
| sec5_7.tex | Table 6 block d AL | `0.77 0.86 0.72 0.78 0.37 0.40` | r1, r2r3 | yes |


## References (check_refs.py): 49 of 51 match their Crossref or DataCite record

| Key | DOI | Source | Record: first author, year, volume, first page | Status |
|---|---|---|---|---|
| Barron2016 | 10.1073/pnas.1520084113 | Crossref | Barron, 2016, 113, 4900 | match |
| Bates2026 | 10.1038/s41586-026-10735-w | Crossref | Bates, 2026, 656, 957 | match |
| Berg2026 | 10.1016/j.cell.2026.08.015 | Crossref | Berg, 2026, 189, 5504 | match |
| Butlin2023 | 10.48550/arXiv.2308.08708 | DataCite | Butlin, 2023, ,  | match |
| Cook2019 | 10.1038/s41586-019-1352-7 | Crossref | Cook, 2019, 571, 63 | match |
| Cover2006 | 10.1002/047174882X | Crossref | Cover, 2005, ,  | check: year |
| Doerig2019 | 10.1016/j.concog.2019.04.002 | Crossref | Doerig, 2019, 72, 49 | match |
| Dorkenwald2024 | 10.1038/s41586-024-07558-y | Crossref | Dorkenwald, 2024, 634, 124 | match |
| Eckstein2024 | 10.1016/j.cell.2024.03.016 | Crossref | Eckstein, 2024, 187, 2574 | match |
| Fields2021 | 10.1093/nc/niab013 | Crossref | Fields, 2021, 2021, niab013 | match |
| Fields2024 | 10.3390/e26030194 | Crossref | Fields, 2024, 26, 194 | match |
| Fields2025 | 10.1093/nc/niaf009 | Crossref | Fields, 2025, 2025, niaf009 | match |
| Friston2020 | 10.3390/e22050516 | Crossref | Friston, 2020, 22, 516 | match |
| Friston2021 | 10.1162/netn_a_00175 | Crossref | Friston, 2021, 5, 211 | match |
| Fuchs1999 | 10.1109/18.761271 | Crossref | Fuchs, 1999, 45, 1216 | match |
| He2024 | 10.48550/arXiv.2404.03176 | DataCite | He, 2024, ,  | match |
| Gouwens2009 | 10.1523/JNEUROSCI.0764-09.2009 | Crossref | Gouwens, 2009, 29, 6239 | match |
| Henrici1962 | 10.1007/BF01386294 | Crossref | Henrici, 1962, 4, 24 | match |
| Horodecki1996 | 10.1016/S0375-9601(96)00706-2 | Crossref | Horodecki, 1996, 223, 1 | match |
| Horodecki2003 | 10.1142/S0129055X03001709 | Crossref | Horodecki, 2003, 15, 629 | match |
| Hulse2021 | 10.7554/eLife.66039 | Crossref | Hulse, 2021, 10, e66039 | match |
| Kim2017 | 10.1126/science.aal4835 | Crossref | Kim, 2017, 356, 849 | match |
| Klein2025 | 10.1098/rstb.2024.0301 | Crossref | Klein, 2025, 380, 20240301 | match |
| Kleiner2021 | 10.1093/nc/niab001 | Crossref | Kleiner, 2021, 2021, niab001 | match |
| Kopel2026a | 10.1016/j.biosystems.2026.106004 | Crossref | Kopel, 2026, 270, 106004 | match |
| Kopel2026b | 10.48550/arXiv.2608.13764 | DataCite | Kopel, 2026, ,  | match |
| Kopel2026d | 10.48550/arXiv.2609.33054 | DataCite | Kopel, 2026, ,  | match |
| Kopel2026e | 10.5281/zenodo.24223802 | DataCite | Kopel, 2026, ,  | match |
| Kopel2026f | 10.5281/zenodo.24224168 | DataCite | Kopel, 2026, ,  | match |
| Lahav2022 | 10.3389/fpsyg.2021.704270 | Crossref | Lahav, 2022, 12, 704270 | match |
| Lambiotte2015 | 10.1109/TNSE.2015.2391998 | Crossref | Lambiotte, 2014, 1, 76 | match |
| Lamme2006 | 10.1016/j.tics.2006.09.001 | Crossref | Lamme, 2006, 10, 494 | match |
| Landauer1961 | 10.1147/rd.53.0183 | Crossref | Landauer, 1961, 5, 183 | match |
| Levin2017 | 10.1090/mbk/107 | Crossref | Levin, 2017, ,  | match |
| Lin2024 | 10.1038/s41586-024-07968-y | Crossref | Lin, 2024, 634, 153 | match |
| Liu2013 | 10.1073/pnas.1220560110 | Crossref | Liu, 2013, 110, 10294 | match |
| Margolus1998 | 10.1016/S0167-2789(98)00054-2 | Crossref | Margolus, 1998, 120, 188 | match |
| Peres1996 | 10.1103/PhysRevLett.77.1413 | Crossref | Peres, 1996, 77, 1413 | match |
| Polyanskiy2015 | 10.1109/TIT.2015.2482978 | Crossref | Polyanskiy, 2016, 62, 35 | match |
| Ramstead2023 | 10.48550/arXiv.2305.02205 | DataCite | Ramstead, 2023, ,  | match |
| Schlegel2024 | 10.1038/s41586-024-07686-5 | Crossref | Schlegel, 2024, 634, 139 | match |
| Seelig2015 | 10.1038/nature14446 | Crossref | Seelig, 2015, 521, 186 | match |
| Solms2018 |  |  | , , ,  | no DOI |
| Tegmark2000 | 10.1103/PhysRevE.61.4194 | Crossref | Tegmark, 2000, 61, 4194 | match |
| Tegmark2015 | 10.1016/j.chaos.2015.03.014 | Crossref | Tegmark, 2015, 76, 238 | match |
| Trefethen2005 | 10.1515/9780691213101 | Crossref | Trefethen, 2005, ,  | match |
| TurnerEvans2017 | 10.7554/eLife.23496 | Crossref | Turner-Evans, 2017, 6, e23496 | match |
| TurnerEvans2020 | 10.1016/j.neuron.2020.08.006 | Crossref | Turner-Evans, 2020, 108, 145 | match |
| Uhlmann1976 | 10.1016/0034-4877(76)90060-4 | Crossref | Uhlmann, 1976, 9, 273 | match |
| Watrous2018 | 10.1017/9781316848142 | Crossref | Watrous, 2018, ,  | match |
| Zurek2003 | 10.1103/RevModPhys.75.715 | Crossref | Zurek, 2003, 75, 715 | match |

