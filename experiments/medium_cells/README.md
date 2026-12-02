## Medium cells

**Question.** The medium cells only close the mesh around the organoid. Do their volume stiffness
(kv, default 10) and area stiffness (kS, default 1) change the organoid's growth?

**How to run** (from the repository root):

```bash
COMMON="--init-dir experiments/fiber_bond_fraction/inputs/p1.0_seed7 --engine build/tvm --seed 7
        --engine-seed 7 --t-link 1 --t-end 80 --face-center-forces exact --doubling-time 10 --no-movie"
python3 run_growth.py $COMMON --name medium_cells/baseline
python3 run_growth.py $COMMON --name medium_cells/soft_volume --medium-kv 1
python3 run_growth.py $COMMON --name medium_cells/soft_area --medium-ks 0.1
python3 experiments/medium_cells/medium_cells.py    # results/medium_cells.png
```

Only the medium cells change; the organoid's cells keep kv = 10 and kS = 1, and everything below
is measured on the organoid's cells. Settings that differ from the driver's defaults: doubling
time 10 (default 20), linkers from t = 1 (default 5), exact face-centre forces (default legacy).

**Result.** Up to t = 80 a ten times softer medium barely changes growth, but a softer medium area
lowers the late rise of the pressure. At t = 80:

| run | organoid cells | median P | P rise from t = 60 | mean cell area |
|---|---|---|---|---|
| baseline: medium kv 10, kS 1 | 782 | 2.68 | +0.40 | 5.16 |
| medium kv 1, kS 1 | 747 | 2.59 | +0.35 | 5.21 |
| medium kv 10, kS 0.1 | 793 | 2.46 | +0.24 | 5.19 |

The medium is a fixed layer of 341 cells around the organoid, and the growing organoid thins it:
from t = 1 to 80 the share of medium cells that touch the organoid goes from 28% to 83%, their
mean volume from 0.94 to 0.87 (target 1) and their mean area from 5.69 to 5.96 (target 5.6). Its
stiffness will likely matter more in runs longer than t = 80. One seed per run, so the run-to-run
noise is unknown; the window t = 60-80 was chosen after seeing the curves (`medium_cells.png`).
