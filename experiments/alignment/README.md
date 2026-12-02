## Fiber alignment around the organoid

**Question.** As the organoid grows, the fibers next to it turn until they wrap around it. Which force
does that: the cell-fiber contact, or the pull of the cell-ECM linkers? And what changes when the
linkers are passive (rest length = length at attachment) instead of attaching stretched?

**Runs.** Four runs from t = 0 that differ in one force only. All use the p = 1.0 gel of seed 7,
exact face-center forces, mesh validation, T = 1e-4, doubling time 10 and one shared seed:

```bash
COMMON="--init-dir experiments/fiber_bond_fraction/inputs/p1.0_seed7 --seed 7 --engine-seed 7 \
  --t-start 0 --t-link 1 --t-end 80 --doubling-time 10 --face-center-forces exact \
  --validate-topology --link-rules biology --no-movie"
python3 run_growth.py --name contact_and_links/all_forces        $COMMON --contact 50 0.2
python3 run_growth.py --name contact_and_links/passive_links  $COMMON --contact 50 0.2 --link-rest attach
python3 run_growth.py --name contact_and_links/no_link_force $COMMON --contact 50 0.2 --link-ks 0
python3 run_growth.py --name contact_and_links/no_contact    $COMMON --contact 0 0.2
python3 experiments/alignment/alignment_mechanism.py --t-ref 40 [--video]
```

`alignment_mechanism.py` writes `results/alignment_mechanism.csv` and `.png`. S = <(3 cos^2 - 1)/2>
of each segment against the radial direction (-0.5 = wrapped, 0 = random); "tracked" follows the
segments that are in the shell R to R+2 at t_ref.

**Result.** S of the segments in the shell at t = 40, followed to t = 80:

| Run | S, t = 40 -> 80 | fiber points inside cells at t = 80 |
|---|---|---:|
| all forces | -0.137 -> -0.470 | 0 |
| passive linkers | -0.112 -> -0.428 | 0 |
| no linker force | -0.109 -> -0.491 | 0 |
| no contact | -0.036 -> -0.071 | 1,555 |

Contact causes the wrapping: the growing tissue pushes the fibers flat, and without contact they
barely turn and pass through the cells. The linkers change the result by about 10%. All four tissues
end at about the same size (radius 5.75 to 5.97). One seed per condition.

A shorter test continued the p = 1.0, seed 7 run from t = 80 to 94 at T = 0, with fixed and with
passive linkers (`compare_pilots.py`, `render_linker_video.py`). Started from a state already shaped
by 80 time units of pulling linkers, the passive linkers turned the same fibers about a third as much
(change in S -0.028 vs -0.083). The full runs above supersede that estimate of the linker share.

`compare_alignment.py` compares the movie's alignment measure (segment midpoints, shell R to R+2)
with endpoint and length-weighted variants and with the original analysis scripts' measure on the
same snapshots.

The four runs above are in `runs/`. The runs read by `compare_pilots.py`, `render_linker_video.py`
and `compare_alignment.py` (`jen_*_p1_s7`, `ecm_p*_s7`, `extended_ecm_*`) are archived outside the
repository.
