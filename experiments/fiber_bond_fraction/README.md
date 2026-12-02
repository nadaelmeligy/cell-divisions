## Fiber bond fraction and gel-organoid feedback

**Question.** As the organoid grows it pushes the fibers, which could change how hard the gel pushes
back on the outer cells and so which cells grow or move. Does that happen in the model, and what
does the fraction p of fiber bonds the gel keeps do?

**Setup.** Pressure-limited growth (P_h = 6), biology linker rules, cell-fiber contact (k = 50,
range 0.2), the 29-cell start. Gels: `scripts/tvm/ECM64.py --hole-radius 2.5 --p <p> --seed <s>` in
`inputs/`; p = 1.0 / 0.9 / 0.8 / 0.7 gives 3.88 / 3.59 / 3.20 / 2.82 bonds per node. Half gels
(`--p 1.0 --p-left 0.7`) are well connected on one half and loose on the other; each seed (7-10) is
run twice, mirrored.

**How to run** (from the repository root):

```bash
bash experiments/fiber_bond_fraction/run_sweep.sh          # 12 uniform-gel runs, t = 0-80
python3 experiments/fiber_bond_fraction/analyse.py         # timeseries, profiles, summary.csv
python3 experiments/fiber_bond_fraction/half_gel.py        # drift statistics, half_gel.png
python3 experiments/fiber_bond_fraction/half_gel.py linker # linker test, linker_test.png
python3 experiments/fiber_bond_fraction/feedback_screen.py # cell-rule screen
python3 experiments/fiber_bond_fraction/cavity_expansion.py --periodic --cases p1.0:0.001   # push-back
```

Half-gel runs: `python3 run_growth.py --name half_<side>_s<s> --init-dir
experiments/fiber_bond_fraction/inputs/half_<side>_seed<s> --seed <s> --t-start 0 --t-link 1 --t-end 80
--no-movie`. Runs are continued with `--start-from runs/<name>` (cells that pull: add
`--shrink-start 80 --shrink-speed 0.2`). The linker test reruns the seed-7 pair with `--engine-seed 7`,
once as is, once with `--link-ks 0` and once with `--link-rest attach`.

**Results.**

1. *The gel is reshaped, looser gels more.* By t = 80 the fibers near the organoid have turned 22
   degrees (p = 1.0) to 30 degrees (p = 0.7). Early on the linkers pull fibers to point at the
   organoid; once it reaches them (t ~ 60-80) the fibers at its surface lie flat around it, about
   twice as dense as before (`results/timeseries.png`, `profiles.png`).
2. *Feedback on growth exists but is weak.* Up to t = 80 growth is the same for every p. At t = 130
   (3 gels), p = 1.0 vs 0.7 gives 3.5x the fiber stretch near the organoid, a mean cell pressure
   higher by 0.13-0.17 and 1-7% fewer cells (`feedback_long.png`). The relaxed gel barely resists
   expansion until about 30% cavity strain, and even at 100% pushes back only about 0.8 at p = 1.0
   and about 0 at p = 0.7 (`cavity_expansion.png`), while cells sit at P ~ 2 and growth stops at 6.
3. *Durotaxis.* The organoid moves toward the well-connected half of a half gel: +0.20 (95% CI
   0.10-0.29, 6% of the radius) by t = 80 over 4 mirror pairs, against the y/z noise (z = 7.8). It
   starts before the organoid touches the gel; the net linker pull accounts for 90-110% of the drift.
   After contact the drift slows unless the cells pull (`half_gel.png`).
4. *Cells that pull raise their own pressure.* With linkers shrinking from t = 80, surface-cell
   pressure rises by 0.4-0.7 and growth slows slightly, because the surface cells are deformed
   (more area, more cortex tension), not because the gel tightens (`feedback_screen.png`).
5. *The drift needs the linker force.* The seed-7 mirror pair, rerun with the same seeds after the
   force-balance fix: +0.15 toward the well-connected half by t = 80 with the usual linkers, -0.005
   with the linker force off and -0.03 with passive linkers; sideways drift stays below 0.02.
   One seed pair (`linker_test.png`).

The bending energy 1/2 kb (1 + cos theta)^2 has no stiffness against small bends, so raising kb
barely stiffens the gel; `--fiber-bend wlc` (kb (1 + cos theta)) resists earlier
(`cavity_expansion.py --bend wlc`). Results 1-4 were run before the force-balance fix (medium
cells now push on all their corners, `CHANGES.md`); the mirror pairs cancel the net kicks it removed.

The gels in `inputs/` were made before `ECM64.py` sorted the loop-cutting step and split the
middle planes of half gels evenly; regenerating them changes about 3% of the segments.
`runs/fiber_bond_fraction/p*_seed*` and `runs/stiffness_gradient/*` are in `runs/`; the other runs read here
(`ecm_p*_s*`, `fb_*`, the half gels of seeds 8-10) are archived outside the repository.
