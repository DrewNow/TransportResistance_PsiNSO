"""ICSD selection pipeline for the Psi_NSO structure pool. Requires local
ICSD access (full_icsd.pickle: ids, composition, cif, structure_type; and
full_icsd_isordered_phase.csv: ids, order) -- not redistributed here.

Usage: python dataworkflow.py
"""
import os
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from pymatgen.core import Composition, Structure

warnings.filterwarnings("ignore")

# Point ICSD_DATA at your own local ICSD extraction (see README).
ICSD_DATA = Path(os.environ.get("ICSD_DATA", "icsd")).expanduser()
FULL_ICSD_PICKLE = ICSD_DATA / "full_icsd.pickle"
ORDER_CSV = ICSD_DATA / "full_icsd_isordered_phase.csv"
OUT = Path(__file__).resolve().parent / "data" / "icsd_pool_labelled.pickle"

MOBILE_IONS = {"Li": "Li1+", "Na": "Na1+", "K": "K1+", "Mg": "Mg2+",
               "Zn": "Zn2+", "Ca": "Ca2+", "Ag": "Ag1+", "Cu": "Cu1+"}
UNLABELLED = "False"  # ICSD's own encoding of "no structure type assigned"
N_WORKERS = 7


def parse(cif):
    try:
        s = Structure.from_str(cif, fmt="cif")
    except Exception:
        return None, None
    elements = {"".join(c for c in str(e) if c.isalpha()) for e in s.composition.elements}
    mobile = next((el for el in MOBILE_IONS if el in elements), None)
    return s.composition.reduced_formula, mobile


def formula_relation(raw, reduced):
    if reduced is None:
        return "unparsed"
    try:
        a, b = Composition(str(raw).strip("'")).get_el_amt_dict(), Composition(reduced).get_el_amt_dict()
    except Exception:
        return "unparsed"
    if set(a) != set(b):
        return "different"
    ratios = np.array([b[e] / a[e] for e in a])
    if not np.allclose(ratios, ratios[0], rtol=1e-6, atol=1e-9):
        return "different"
    return "ok" if abs(ratios[0] - round(ratios[0])) < 1e-6 else "different"


def normalize_structure_type(x):
    if isinstance(x, list):
        return UNLABELLED if not x else str(x)
    if isinstance(x, bool):
        return UNLABELLED if not x else str(x)
    return str(x)


def main():
    df = pd.read_pickle(FULL_ICSD_PICKLE)
    df["structure_type"] = df["structure_type"].apply(normalize_structure_type)

    order = pd.read_csv(ORDER_CSV)[["ids", "order"]]
    order["ids"] = order["ids"].astype(int)
    df["_id_int"] = df["ids"].astype(int)
    df = df.merge(order, left_on="_id_int", right_on="ids", how="left", suffixes=("", "_o")).drop(columns=["ids_o"])

    with Pool(N_WORKERS) as pool:
        parsed = pool.map(parse, df["cif"].tolist(), chunksize=200)
    df["reduced_formula"] = [p[0] for p in parsed]
    df["mobile_ion"] = [p[1] for p in parsed]

    # stage 1: composition must agree with the CIF-derived reduced composition
    rel = df.apply(lambda r: formula_relation(r["composition"], r["reduced_formula"]), axis=1)
    df = df[rel == "ok"].copy()

    # stage 2: dedup on (reduced_formula, structure_type); unlabelled rows exempt
    # (that key is not discriminating for them -- see main.tex sec:pool)
    df["_ord_pri"] = np.where(df["order"] == True, 0, np.where(df["order"] == False, 2, 1))  # noqa: E712
    labelled = df[df["structure_type"] != UNLABELLED].sort_values("_ord_pri")
    labelled = labelled.drop_duplicates(["reduced_formula", "structure_type"], keep="first")
    df = pd.concat([labelled, df[df["structure_type"] == UNLABELLED]], ignore_index=True)

    # stage 3: ordered structures only
    df = df[df["order"] == True].copy()  # noqa: E712

    # stage 4: split off unlabelled, restrict to cation-containing
    # (MOBILE_IONS excludes H: it is as often a hydride anion in ICSD)
    df = df[df["structure_type"] != UNLABELLED]
    df = df[df["mobile_ion"].notna()]

    df[["ids", "reduced_formula", "structure_type", "mobile_ion", "cif"]].to_pickle(OUT)
    print(f"{len(df)} structures -> {OUT}")


if __name__ == "__main__":
    main()
