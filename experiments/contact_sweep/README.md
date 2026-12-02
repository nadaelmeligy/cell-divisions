## Contact-force sweep

**Question.** Contact is what lays the fibers flat around the growing organoid
(`experiments/alignment`). Does that depend on the form of the contact force,
E = 1/2 k ds max(0, delta - s)^2 per fiber test point (`Energy/CellFiberContact.cpp`), or on how
that force is spread along a segment?

**How to run.** The gel alone, no cells or linkers: a rigid sphere grows quasi-statically in the
organoid's hole (R = 3.0 -> 6.6, gel clamped beyond R_far = 20) with the engine's fiber energies
(ks = 10, original bend kb = 0.001), as `experiments/fiber_angle/cavity_angle.py` "static".

```bash
for k in 10 50 250; do for d in 0.1 0.2 0.4; do
  python3 experiments/contact_sweep/sweep.py $k $d > experiments/contact_sweep/results/log_k${k}_d${d}.txt
done; done
python3 experiments/contact_sweep/node_only.py
```

`sweep.py` writes `results/k{K}_d{DELTA}.csv`: S of the segments in the shell R to R+2
(-0.5 = all flat), the share of the push carried by flat fibers (|cos psi| < 0.2), the push-back
pressure and the deepest fiber point inside the sphere. `node_only.py` applies the contact to the
nodes only (test points at w = 0 and 1), so no contact force can rotate a segment, and writes
`results/node_only.csv`.

**Result.**

| k | delta | S at R = 3.0 | R = 4.8 | R = 6.6 | flat share of push | push (R = 6.6) | deepest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.1 | -0.05 | -0.22 | -0.25 | 0.98 | 0.77 | 0.26 |
| 10 | 0.2 | -0.07 | -0.24 | -0.29 | 0.98 | 0.82 | 0.27 |
| 10 | 0.4 | -0.12 | -0.26 | -0.32 | 0.97 | 0.98 | 0.29 |
| 50 | 0.1 | -0.05 | -0.23 | -0.29 | 1.00 | 0.83 | 0.11 |
| 50 | 0.2 | -0.07 | -0.24 | -0.30 | 1.00 | 0.89 | 0.11 |
| 50 | 0.4 | -0.12 | -0.27 | -0.32 | 1.00 | 1.06 | 0.12 |
| 250 | 0.1 | -0.05 | -0.23 | -0.29 | 1.00 | 0.84 | 0.04 |
| 250 | 0.2 | -0.07 | -0.24 | -0.30 | 1.00 | 0.92 | 0.04 |
| 250 | 0.4 | -0.12 | -0.27 | -0.32 | 1.00 | 1.10 | 0.05 |

The flattening does not depend on the contact's stiffness or range: over a 25x range in k and 4x
in delta, S at R = 6.6 stays between -0.25 and -0.32 and flat fibers carry 97-100% of the push.
Softer contact lets fibers sink deeper and lowers the push by at most ~20%.

With contact on the nodes only, the same strands (midpoints starting 3.15 to 5.15 from the center)
end just as flat (S = -0.49 at R = 6.0 in the collagen-like gel and -0.50 in the Matrigel-like mesh,
the same as with contact along the segment). The flattening comes from the geometry of a growing
ball pushing on a connected gel (radial squeeze, hoop stretch), not from how the contact force is
spread. Friction and other force laws (Hertz, hard wall) are not covered.
