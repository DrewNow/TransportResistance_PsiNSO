"""BVSE descriptor computation (X1 roughness, X2 barrier, X3 percolation
dimensionality) and Psi_NSO for the pool built by dataworkflow.py. Requires
bvlain (pip install bvlain) and pymatgen.

Usage: python bvse_scoring.py
"""
import tempfile
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from bvlain import Lain

warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
POOL = HERE / "data" / "icsd_pool_labelled.pickle"
OUT = HERE / "data" / "pool_psi_nso.csv"

RESOLUTION, R_CUT, K, E_CUT, DELTA = 0.2, 10.0, 100, 5.0, 1.5
KB_EV, TEMPERATURE = 8.617333262e-5, 300.0
N_WORKERS = 7


def score_one(row):
    with tempfile.NamedTemporaryFile(suffix=".cif", mode="w", delete=False) as f:
        f.write(row["cif"])
        path = f.name
    try:
        calc = Lain(verbose=False)
        calc.read_file(path)
        grid = np.array(calc.bvse_distribution(mobile_ion=row["mobile_ion"], r_cut=R_CUT,
                                                resolution=RESOLUTION, k=K)).flatten()
        barriers = calc.percolation_barriers(encut=E_CUT)
        e1d, e2d, e3d = (barriers.get(k, np.nan) for k in ("E_1D", "E_2D", "E_3D"))

        # bvlain's "not found" sentinel is +inf as well as NaN; np.isfinite
        # catches both, unlike a bare `not np.isnan(...)` check.
        perc_dim = 3 if np.isfinite(e3d) else 2 if np.isfinite(e2d) else 1 if np.isfinite(e1d) else 0
        x2 = next((e for e in (e3d, e2d, e1d) if np.isfinite(e)), np.nan)

        e_min = float(np.nanmin(grid))
        accessible = grid[grid <= e_min + DELTA]
        x1 = float(np.std(accessible)) if len(accessible) > 1 else float(np.std(grid))

        beta = 1 / (KB_EV * TEMPERATURE)
        psi = beta * x2 + (beta * x1) ** 2 - np.log(perc_dim) if perc_dim > 0 else np.nan
        return dict(id=row["ids"], composition=row["reduced_formula"],
                    structure_type=row["structure_type"], X1=round(x1, 4),
                    X2=round(x2, 4) if np.isfinite(x2) else None,
                    X3=perc_dim if perc_dim > 0 else None,
                    psi_nso=round(psi, 2) if np.isfinite(psi) else None)
    except Exception:
        return dict(id=row["ids"], composition=row["reduced_formula"],
                    structure_type=row["structure_type"], X1=None, X2=None, X3=None, psi_nso=None)
    finally:
        Path(path).unlink(missing_ok=True)


def main():
    pool = pd.read_pickle(POOL).to_dict("records")
    with Pool(N_WORKERS) as p:
        results = p.map(score_one, pool, chunksize=10)
    out = pd.DataFrame(results).dropna(subset=["psi_nso"])
    out.to_csv(OUT, index=False)
    print(f"{len(out)}/{len(pool)} scored with finite Psi_NSO -> {OUT}")


if __name__ == "__main__":
    main()
