# Ψ_NSO — a bond-valence-landscape transport descriptor for ionic conductors

Analysis code for:

> A. Vasylenko, *Energy landscape descriptors as transport proxies for ionic
> conductors*, Condensed Matter Physics **29** (4), 43505 (2026).
> doi:10.5488/CMP.29.43505

Ψ_NSO reduces the Zubarev nonequilibrium-statistical-operator memory kernel to
three statistics of a bond valence site energy (BVSE) landscape:

```
Ψ_NSO  =  β ΔE_perc  +  β² ε²  −  ln d_perc            (paper, eq. 2.8)
```

with `X₁ = ε` (landscape roughness), `X₂ = ΔE_perc` (percolation barrier) and
`X₃ = d_perc` (percolation dimensionality), evaluated at *T* = 300 K
(β ≃ 38.7 eV⁻¹).

## What is in this repository

| File | Paper section |
|---|---|
| `dataworkflow.py` | §3.2 — builds the ordered, deduplicated ICSD structure pool |
| `bvse_scoring.py` | §3.1 — computes X₁, X₂, X₃ and Ψ_NSO for that pool |
| `data/pool_psi_nso.csv` | §4.2 — the resulting descriptor values, 5 802 rows |
| `data/mp/` | §3.2 — the two Materials Project additions to the pool |

Two scripts, run in order. Settings in `bvse_scoring.py` are those stated in
§3.1 and are not parameterised: grid resolution 0.2 Å, `r_cut` = 10 Å,
*k* = 100, percolation ceiling `E_cut` = 5.0 eV, accessible-window
Δ = 1.5 eV, *T* = 300 K.

## What is *not* here, and why

* **The ICSD extraction.** `dataworkflow.py` reads a local ICSD dump; ICSD is
  licensed and no structural data are redistributed here. See below.
* **Figure and table scripts.** The paper's figures are generated downstream of
  `bvse_scoring.py` and are not part of the analysis.
* **The external-validation pipeline** (§3.3, §4.1 — the *n* = 94 set, Table 1,
  Table A1). That analysis resolves compositions from the Liverpool Li-ion
  conductivity database (Hargreaves *et al.*, npj Comput. Mater. **9**, 9
  (2023)) against Materials Project and is not reproduced here; both source
  datasets are public and independently available.

## Reproducing the pool

```bash
pip install bvlain==0.24.8 pymatgen pandas numpy

export ICSD_DATA=/path/to/your/icsd        # see below
python dataworkflow.py                      # -> data/icsd_pool_labelled.pickle
python bvse_scoring.py                      # -> data/pool_psi_nso.csv
```

`$ICSD_DATA` must contain:

* `full_icsd.pickle` — columns `ids`, `composition`, `cif`, `structure_type`
* `full_icsd_isordered_phase.csv` — columns `ids`, `order`

`dataworkflow.py` applies, in order: composition/CIF agreement, deduplication on
(reduced composition, structure type), ordered structures only, and restriction
to structures containing at least one of Li, Na, K, Mg, Ca, Zn, Ag, Cu (H is
excluded — in ICSD it occurs both as hydride anion and as a mobile cation).
From the 200 809-entry extraction this leaves **11 598** structures.

### The two Materials Project additions

LGPS and argyrodite have no ordered representative in ICSD, so one ordered
ground-state structure for each was taken from Materials Project, giving the
**11 600** of §3.2. Both are in `data/mp/` (CC BY 4.0, Jain *et al.*, APL Mater.
**1**, 011002 (2013)):

| File | MP id | Ψ_NSO |
|---|---|---|
| `argyrodite_mp-985592.cif` | mp-985592, Li₆PS₅Cl | 187.5 |
| `LGPS_mp-696138.cif` | mp-696138, Li₁₀GeP₂S₁₂ | 179.5 |

`dataworkflow.py` builds the ICSD part only; append these two before scoring to
reproduce the full 11 600.

### The descriptor table

Of the 11 600, 6 636 resolve oxidation states and complete BVSE scoring, and
**5 802** of those return a finite Ψ_NSO. Those are the rows of
`data/pool_psi_nso.csv`:

| column | |
|---|---|
| `id` | ICSD collection code (or MP id for the argyrodite addition) |
| `composition` | reduced formula |
| `structure_type` | ICSD structure-type label |
| `X1`, `X2` | roughness ε and percolation barrier ΔE_perc, eV |
| `X3` | percolation dimensionality d_perc |
| `psi_nso` | Ψ_NSO at 300 K |

No atomic coordinates, cell parameters or other structural data are included.

The table has median Ψ_NSO = 300, interquartile range 241–367, and splits
4 542 / 774 / 486 over `d_perc` = 3 / 2 / 1, reproducing §4.2 and figure 2a.

Two caveats for anyone reusing it:

* **LGPS is not a row of this table.** Its table 2 values were obtained by
  scoring `data/mp/LGPS_mp-696138.cif` through the same pipeline and settings,
  not as part of the 5 802-row run. The other four benchmarks are rows here
  (ICSD 183669, 183685, 067545 and `argyrodite_mp-985592`) and match table 2.
* **The family grouping behind figure 2b is not included.** It maps several
  ICSD structure-type labels onto each named prototype family, so the family
  medians of §4.2 cannot be reproduced by exact matching on `structure_type`
  alone.

Benchmark values in table 2, as scored by this pipeline:

| Material | source | X₂ (eV) | X₁ (eV) | d_perc | Ψ_NSO |
|---|---|---|---|---|---|
| Li₁₀GeP₂S₁₂ (LGPS) | mp-696138 | 0.615 | 0.324 | 3 | 180 |
| LiTi₂(PO₄)₃ (NASICON) | ICSD 183669 | 0.664 | 0.324 | 3 | 181 |
| Li₆PS₅Cl (argyrodite) | mp-985592 | 0.293 | 0.344 | 3 | 188 |
| Li₇La₃Zr₂O₁₂ (LLZO, tet.) | ICSD 183685 | 0.547 | 0.360 | 3 | 214 |
| NaAl₁₁O₁₇ (β-alumina) | ICSD 067545 | 0.146 | 0.416 | 2 | 264 |

Ψ_NSO is a screening signal, not a validated conductivity estimator: against
reported room-temperature conductivity for 94 lithium compounds it shows no
detectable association (Spearman ρ = −0.163, *p* ≈ 0.12; ROC AUC = 0.602). See
§4.1 and §5 of the paper.

## Licence

Code: MIT (`LICENSE`). The Materials Project CIFs in `data/mp/` are CC BY 4.0.

To respect the ICSD licence, `data/pool_psi_nso.csv` carries only collection
codes, reduced formulae, structure-type labels and derived quantities. No ICSD
structural data are redistributed.
