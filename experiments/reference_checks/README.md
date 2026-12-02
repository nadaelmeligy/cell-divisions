## Reference and regression checks

**Question.** Does the engine agree with the Rust TVM reference, do restarts reproduce a straight
run exactly, does a rejected neighbor swap leave a valid mesh, and do the faster code paths
(in-memory division, grid contact search) give the same results as the original ones?

**How to run** (from the repository root, after `./compile.sh`):

```bash
LIBS="build/Run/librun.a build/Vertex/libvertex.a build/Edge/libedge.a build/Polygon/libpolygon.a
      build/Cell/libcell.a build/Energy/libenergy.a build/Reconnection/libreconnection.a build/ECM/libECM.a"
c++ -std=c++11 -O2 -DTVM_NO_MAIN -o build/tao_reference_check \
    experiments/reference_checks/tao_reference_check.cpp tvm.cpp $LIBS $LIBS
python3 experiments/reference_checks/check_tao_port.py "$PWD/build/tvm" "$PWD/build/tao_reference_check"
python3 experiments/reference_checks/check_driver_restart.py
python3 experiments/reference_checks/check_swap_rollback.py
python3 experiments/reference_checks/check_division_memory.py
python3 experiments/reference_checks/check_contact_grid.py BASE_TVM build/tvm [RUN_DIR]
```

| Check | What it checks |
|---|---|
| `check_tao_port.py`, `tao_reference_check.cpp` | forces, volumes, energies and noise on the periodic 64-cell reference tissue in `fixtures/tao_periodic64` (Rust TVM, commit 1676eb89); exact segment endpoints; swap interval independent of dt; a restart with noise reproduces a straight run; skipping VTK output changes nothing; a malformed mesh is refused; rejected swaps are rolled back |
| `check_driver_restart.py` | the same restart check through `run_growth.py`, with noise and divisions: a run stopped at t = 3 and continued ends byte-identical to a straight run; a new engine seed makes it differ |
| `check_swap_rollback.py` | after many forced swap rejections the mesh is still valid, checked by separate Python code (closed faces and cells, Euler relation, cell volumes tile the box exactly) |
| `check_division_memory.py` | `divide_cells_memory` and `divide_cells` write identical files, daughters, target volumes and random state, including forced failed attempts (retries, reload, skip) |
| `check_contact_grid.py` | one engine unit from a saved state: an engine built before the grid search, the new engine, and the new engine with `contact_search brute` write identical files |
| `face_center_gradient_check.cpp`, `contact_link_check.cpp` | finite-difference checks of the exact face-center forces, and small contact and linker force cases |

**Result.** All checks pass. The division and contact checks use the saved states of
`runs/contact_and_links/all_forces`; on those, 16 cuts at t = 80 take 3.3 s instead of 93 s, and one engine unit
16 s instead of 69 s.
