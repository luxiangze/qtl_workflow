Scripts adapted from the Clark lab eQTL repository (commit 10cc872):

  Meiyuan Ji, University of Utah
  https://github.com (eQTL mapping in Tetranychus urticae)
  License: MIT (see the LICENSE file copied from that repository)

Local changes: removed HPC-hardcoded paths, made MPI optional by using
one Snakemake job per sample, and added CLI arguments where the original
scripts used fixed directories.

Figure reproduction under `figures/` follows the visualization notebooks of
https://github.com/rmclarklab/mite_eQTL at commit `ac3cbf6` (MIT), archived at
https://doi.org/10.5281/zenodo.7992545. The R scripts are local implementations:
input schemas, colors and panel mappings follow Ji et al. 2023; the circle
geometry is implemented locally in base R. Source Data and supplementary table
extracts have separate provenance and are not relicensed under the code's MIT
license. See `figures/README.md` for the sources and interpretation limits.
