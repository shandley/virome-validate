"""Extract CDS from phold predictions by product keyword."""

from __future__ import annotations

import pandas as pd
from pathlib import Path


def extract_cds_by_family(
    predictions_path: str | Path,
    search_terms: list[str],
    catalog_name: str = "unknown",
) -> pd.DataFrame:
    """Extract CDS matching search terms from a phold predictions TSV."""
    df = pd.read_csv(predictions_path, sep="\t", low_memory=False)
    df["catalog"] = catalog_name

    mask = pd.Series(False, index=df.index)
    for term in search_terms:
        mask = mask | df["product"].str.contains(term, case=False, na=False)

    return df[mask].copy()


def extract_from_multiple_catalogs(
    prediction_paths: list[tuple[str | Path, str]],
    search_terms: list[str],
) -> pd.DataFrame:
    """Extract CDS from multiple catalog prediction files."""
    dfs = []
    for path, catalog in prediction_paths:
        p = Path(path)
        if not p.exists():
            continue
        matched = extract_cds_by_family(p, search_terms, catalog)
        dfs.append(matched)

    if dfs:
        return pd.concat(dfs, ignore_index=True)
    return pd.DataFrame()
