## A Matrigel-like gel

**Question.** Organoids are grown in Matrigel, a soft basement-membrane gel (laminin, collagen IV,
entactin and a heparan sulfate proteoglycan; Emonard 1987) made of "interconnected thin sheets"
(Kleinman 1986), not in collagen. The model's gel is collagen-like: long straight fibers of
2.83-long segments, held mainly by stretching, with almost no bending stiffness. Does the
flattening of the gel next to a growing organoid also happen in a Matrigel-like gel?

**Proxy.** An FCC lattice where every lattice bond is its own short strand and no bending: a dense
spring mesh that behaves like an elastic solid. `ball_test.py` builds it with spacing a = 1.4 or
1.0; `make_full_gel.py` builds it on the lattice sites of the collagen-like gel
`experiments/ecm_connectivity/inputs/p1.0_seed7` (same hole and box; strands at a site share one
node), in `inputs/mesh_p1.0_seed7/`.

**How to run** (from the repository root):

```bash
python3 experiments/matrigel/ball_test.py 1.4        # growing ball, gel alone
python3 experiments/matrigel/ball_test.py 1.0
python3 experiments/matrigel/ball_cohort.py          # ball test on the full-run gels
python3 experiments/matrigel/make_full_gel.py
COMMON="--seed 7 --engine-seed 7 --t-start 0 --t-link 1 --t-end 80 --doubling-time 10 \
  --face-center-forces exact --validate-topology --contact 50 0.2 --link-rules biology --no-movie"
MESH=experiments/matrigel/inputs/mesh_p1.0_seed7
FIBERS=experiments/ecm_connectivity/inputs/p1.0_seed7
python3 run_growth.py --name gel_type/collagen  --init-dir $FIBERS $COMMON
python3 run_growth.py --name gel_type/collagen_no_links  --init-dir $FIBERS $COMMON --link-ks 0
python3 run_growth.py --name gel_type/matrigel_soft      --init-dir $MESH $COMMON --fiber-ks 2 --fiber-kb 0 --link-node-capacity 3
python3 run_growth.py --name gel_type/matrigel     --init-dir $MESH $COMMON --fiber-ks 10 --fiber-kb 0 --link-node-capacity 3
python3 run_growth.py --name gel_type/matrigel_no_links --init-dir $MESH $COMMON --fiber-ks 10 --fiber-kb 0 --link-ks 0
python3 experiments/matrigel/full_runs.py            # results/full_runs.csv
```

**Result.** In the ball test (rigid ball grown from R = 3.0 to 6.6, gel clamped beyond 20) the mesh
next to the ball also turns flat, about three quarters as strongly as the long fibers (S = -0.23 vs
-0.30 at R = 6.6, both mesh sizes), and flat strands carry all of the push. On the full-run gels the
mesh pushes back about 5x harder than the fibers at ks = 10; ks = 2 matches them (0.67 vs 0.61 at
R = 6.0, `results/ball_cohort.csv`).

The merged mesh has one node per lattice site where the fiber gel has three, so a node holds up to
three linkers here (`--link-node-capacity 3`) to keep the binding slots per site. Full runs, t = 80:

| run | S, same strands | cells | linkers | mean P |
|---|---:|---:|---:|---:|
| `gel_type/collagen` fibers | -0.48 | 903 | 382 | 2.26 |
| `gel_type/matrigel_soft` mesh, ks 2 | -0.48 | 696 | 313 | 2.43 |
| `gel_type/matrigel` mesh, ks 10 | -0.27 | 428 | 226 | 3.78 |
| `gel_type/collagen_no_links` fibers, no linker force | -0.49 | 993 | - | 2.08 |
| `gel_type/matrigel_no_links` mesh ks 10, no linker force | -0.28 | 669 | - | 3.52 |

With the push and the linker slots matched, the Matrigel-like mesh flattens exactly as much as the
fibers. The stiff mesh flattens less with or without linker force, so that difference comes from the
gel's stiffness. Linker force speeds up the early flattening but not the end state. One seed per run;
Matrigel's viscoelasticity and its true pore size are not modeled.

`full_runs.py old` reads the first mesh runs (one linker per node, ks = 10 and 4.5:
`runs/mg_mesh_ks10_p1_s7`, `runs/mg_mesh_ks4.5_p1_s7`, `results/full_runs_old.csv`); those two runs
are archived outside the repository. `runs/contact_and_links/all_forces` and the `gel_type/*` runs are in `runs/`.
