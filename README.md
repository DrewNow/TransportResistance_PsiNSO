# Psi_NSO

Code for $\Psi_{\mathrm{NSO}}$, a bond-valence-landscape transport descriptor for ionic conductors.

## Pipeline

1. `dataworkflow.py` — builds the ICSD structure pool (`data/icsd_pool_labelled.pickle`). Requires local ICSD access, not redistributed here.
2. `bvse_scoring.py` — computes $X_1$ (roughness), $X_2$ (barrier), $X_3$ (percolation dimensionality) and $\Psi_{\mathrm{NSO}}$ via [bvlain](https://github.com/dembart/BVlain) → `data/pool_psi_nso.csv`.
3. `plots/plot_fig2.py` — regenerates the distribution/family-median figure from `data/pool_psi_nso.csv`.

## Requirements

`bvlain`, `pymatgen`, `pandas`, `numpy`, `matplotlib`.

See the paper draft (`../paper_draft_Jubilee/main.tex`) for the theory and validation.
