# Changes in the organoid-growth branch

Changes relative to `upstream/main`. With the original `conf` options the engine behaves as before, apart from the force-balance fix
below: every new feature is switched on by a new `conf` line (`run_growth.py` writes those lines).

## Build

- `compile.sh` works with CMake 4.
- `experiments/reference_checks/` holds the regression checks (reference forces, exact restarts,
  mesh checks); its README gives the build and run commands.
- `.gitignore` covers run outputs, build folders, Python bytecode, Finder metadata and the
  experiment data that the scripts regenerate.

## Engine

New options, each off unless given in `conf`:

| `conf` line | What it does |
|---|---|
| `contact k range` | Cell-fiber contact: fiber test points closer than `range` to a cell face are pushed out, with the opposite force on the face. Without it a growing organoid passes through fibers it is not linked to. |
| `contact_search brute` | Uses the original search over every surface triangle instead of the grid search (same results, slower). |
| `fiber ks l0 kb 1` | Worm-like-chain bending kb (1 + cos theta) instead of 1/2 kb (1 + cos theta)^2, which has no stiffness against small bends. |
| `linkrules python` | The engine keeps the linkers it is given in `links.input` and makes none itself; `toolbox/linkers.py` decides them between segments. A gel node may then hold several linkers. |
| `link_rest attach` | Passive linkers: each linker's rest length is its length when it attaches, saved as a 3rd column of the link files. |
| 7th number of `link` | Time at which the engine creates its own linkers (default 500, as before). |
| `face_center_forces exact` | Exact derivative of the face center (edge-length-weighted edge midpoints) when face-center forces are passed to the corners, as in the Rust TVM. |
| `seed N` | One seeded noise stream per run, saved in `rng.output` and read back from `rng.input`. Without it a random seed is drawn and printed. |
| `dtr T`, `reconnect_origin T` | Neighbor-swap checks every `dtr` from a fixed origin, so a run cut into segments checks at the same times as one long run. |
| `validate_topology on` | Checks the mesh at start-up and every proposed swap (closed faces and cells, positive volumes, volume conserved). A failing swap is undone and counted in `run_summary.txt`. |
| `dump topo P` | Writes the topology files only, no VTK. |
| `medium_kv K` | Volume stiffness of the medium cells around the organoid. Without it the engine keeps 10. |
| `medium_ks K` | Area stiffness of the medium cells, E = K (S - S0)^2. Without it the engine keeps 1. |

Restarts and output:
- `links.input` is read back (`Run::loadLinks`), so linkers survive a restart (they used to be
  written out but never read back, so every continued run had none).
- Restart files `sample.topo` and `ECM.topo` are written with 17 significant digits, and runs stop
  exactly at `t_end`.
- `tvm --runtime-features` prints which of these options the binary supports.
- The contact search uses a 3D grid of face centers and a 2D grid per inside/outside ray; it tests
  the same triangles with the same arithmetic as the original loops.

Fixes:
- The ECM file check in `InitializeAll` tested the cell file instead of the ECM file.
- A shrinking linker rest length could drop below its floor `l1`.
- Force balance: the volume and surface forces of a medium cell skipped the corners touched by three
  or more real cells (`EMPTY CELL CHECK` in `Energy/Volume.cpp` and `Energy/Interface.cpp`), so
  they had no reaction and added up to a net force (about 1% of each term on a grown organoid).
  Medium cells now push on all their corners and every force term sums to zero. This changes
  results: the medium also pushes on those corners.

## Python

- `run_growth.py` (new): runs the engine in one-unit segments; between segments it grows each
  cell's target volume with pressure feedback, divides cells by Hertwig's rule (the new mesh is
  checked before it is used), applies the linker rules and finally renders a movie. Options:
  `python3 run_growth.py --help`. `--start-from` continues a run with its own settings.
- `toolbox/growthViz.py` (new): readers for the engine's files, geometry (signed cell volumes,
  oriented face loops), fiber alignment and rotation around the organoid, and the movies.
- `toolbox/linkers.py` (new): linker rules: capacity from contact area, a single tether kept at
  division, and turnover with rates `k_on` and `k_off`.
- `toolbox/cellDivision.py`: loops over copies of the lists it edits, so a second cut edge in a
  face is not skipped.
- `toolbox/tissue.py`: `write_topo` writes vertex positions with 17 significant digits.
- `scripts/tvm/ECM64.py`: options `--hole-radius`, `--p` (bond probability), `--p-left` (a gel
  that is looser on one side) and `--seed`; the same seed gives the same gel.

## Experiments

One folder per question in `experiments/`, each with a README:

- `alignment`: what makes the fibers wrap around the organoid (contact, not linker pull).
- `contact_sweep`: whether that depends on the form of the contact force.
- `fiber_bond_fraction`: how many fiber bonds the gel keeps, gel-organoid feedback and durotaxis in half gels.
- `fiber_angle`: which fiber angles carry the gel's push-back.
- `reference_checks`: reference, restart, mesh and equivalence checks.
- `stiffness`: shear modulus of the gel and of the tissue.

`sample_init_29cells/` is a 29-cell starting configuration with a gel whose hole fits it.

## Checks

| Check | Result |
|---|---|
| Original `conf` and `sample_init`, t = 0-2 with swaps on and off, against the engine of `upstream/main` | same mesh; positions agree to the original 6-digit output |
| 64-cell reference tissue (`check_tao_port.py`): forces, volumes, energies, noise | matches |
| Engine restart with noise against one long run | byte-identical |
| `run_growth.py` stopped at t = 3 and continued against a straight run | byte-identical, with noise and divisions |
| Rejected swaps, checked by separate Python code | valid mesh, cells tile the box |
| Passive linkers: rest length = attach length, kept across restarts | to 1e-15 |
| Contact and face-center forces against finite differences | match |
| In-memory division and grid contact search against the original paths, including a full run t = 0-80 | identical files; the full run is about 5x faster |

## Known issues (not changed)

- The contact force on a cell face is spread over its corners in a way that can add a small torque
  on irregular faces.
