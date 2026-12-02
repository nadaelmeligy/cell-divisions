## Fiber angle and the gel's push-back

**Question.** A fiber attached to a deforming surface feels the deformation along its own direction,
so how much it resists depends on its angle (Zhang et al., *Polymer* 212 (2021) 123191, Sec. 2B,
Eqs. 4-6). Does that hold in this model, and does it matter for the organoid? psi is the angle
between a fiber segment and the organoid surface's normal where they touch: |cos psi| = 1 end-on,
0 lying flat.

**How to run** (from the repository root):

```bash
python3 experiments/fiber_angle/single_fiber.py      # one fiber, with and without drag (~20 s)
python3 experiments/fiber_angle/cavity_angle.py      # gel alone, growing sphere (~30 min)
python3 experiments/fiber_angle/organoid_angle.py    # organoid runs, t = 90-130 (~15 s)
python3 experiments/fiber_angle/plot_summary.py      # results/fiber_angle_summary.png
python3 experiments/fiber_angle/bud_cavity.py        # round cavity vs a small bud
python3 experiments/fiber_angle/bud_cavity_dynamics.py
```

**Result.** Yes, strongly, in its simplest form: a fiber resists only strain along its own length,
and these fibers cannot take compression at all.

| Test | Result |
|---|---|
| One fiber, no drag | a fiber held on both sides of the push stretches like a string (F = 0.39 at a push of 0.5, held one segment either side); a fiber that ends at the organoid gives essentially nothing (<= 8e-7), whatever its angle |
| One fiber, with drag | end-on fibers buckle early and push about as much as flat ones; only 500x stiffer bending flips the order |
| Gel alone, no drag | at equilibrium every contact is a fiber lying flat on the sphere; cutting 70 flat near-hole segments removes 66-76% of the push-back, cutting 70 end-on ones 55% falling to 9% |
| Gel alone, engine dynamics | flat contacts still give 98-100% of the push-back at p = 1.0 and 90-96% at p = 0.7 |
| Organoid runs | flat-lying fibers give 85% of the push-back while being 48% of the nearby fiber; linkers hold force only when they pull along a fiber (Spearman rho +0.29 to +0.35 at p = 1.0) |

So the gel's push-back depends on how many intact fibers pass around the organoid and how well they
are anchored, not on the fibers pointing at it. The fiber force code matches finite differences
(error 7e-8) and the closest-point-on-triangle code matches brute force (1e-15). One gel seed for
the cavity tests, three run seeds for the organoid analysis.

For a bud, a net under tension T pushes with P = T (kappa1 + kappa2); on a bud's side only the
wrapped fibers are curved. `bud_cavity.py` and `bud_cavity_dynamics.py` compare the contact load per
area on the tip and flanks of a small bud with the same patches of a round cavity.

The organoid runs read by `organoid_angle.py`, `runs/fiber_bond_fraction/p1.0_seed7-9` and
`runs/fiber_bond_fraction/p0.7_seed7-9`, are in `runs/`.
