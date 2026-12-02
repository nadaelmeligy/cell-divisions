# 29-cell starting configuration

- `sample.topo`: a 29-cell spheroid (radius about 2.2).
- `ECM.topo`: a fiber network generated for this spheroid:

      cd sample_init_29cells && python3 ../scripts/tvm/ECM64.py --hole-radius 2.5 --seed 7

  With the default hole radius 5.5 (sized for the 243-cell spheroid) the linkable nodes are at least
  3.96 from every cell face, more than the 3.0 capture distance in `Run::initializeLinks`, so no
  linkers can form. In this network all 36 linkable nodes are within reach, and the closest fiber
  node sits at r = 3.32 (outside the cells).
- `ECM_generation.log`: the generator's output.
