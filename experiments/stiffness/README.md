## Shear modulus of the gel and of the tissue

**Question.** How stiff are the fiber network and the cell tissue at small strain, in model units?

**How to run** (from the repository root):

```bash
python3 experiments/stiffness/measure_network_stiffness.py sample_init_29cells/ECM.topo --kb 0.001 0.1 1
python3 experiments/stiffness/measure_tissue_stiffness.py sample_init_29cells/sample.topo
```

`measure_network_stiffness.py` shears the whole periodic box (Lees-Edwards), relaxes every fiber node
with the engine's stretch and bend energies and uses E(gamma) - E(0) = 1/2 G gamma^2 L^3. It also
prints the affine G (no relaxation), the upper limit. `measure_tissue_stiffness.py` shears a tissue
with its outer vertices clamped and uses the energy of +gamma and -gamma.

**Result.** The networks in this repository (ks = 10, l0 = 2.83, kb = 0.001) have G of about 1e-6 or
less, against an affine G of about 2. With about 3.2 bonds per node, far below the 6 needed for a
stretching-rigid network in 3D, the gel deforms by bending alone at small strain, and bending is
almost free at kb = 0.001. The tissue estimate depends on the clamped boundary (0.9 to 3.8 on the
inputs tried), so it is not a material property.
