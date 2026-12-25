#!/usr/bin/env python
"""Shared utilities for human-mouse developmental gene trajectory analysis.

Cortical and cerebellar entry points reuse the aggregation, comparison, and
plotting functions in this module. Direct execution retains the cerebellar CLI.

The input files are the human and mouse H5AD datasets from Sepp et al.,
"Cellular development and evolution of the mammalian cerebellum".

The analysis deliberately treats donors (not nuclei) as biological replicates.
It produces donor-level pseudobulk expression, exact-stage summaries, a
heuristically aligned six-window cross-species comparison, cell-type-level
trajectory plots, and species-by-development interaction tests. Both Cell
Ontology labels (``cell_type``) and the authors' finer developmental states
(``dev_state``) are analyzed.

Only h5py, numpy, pandas, scipy, and matplotlib are required. The H5AD sparse
matrices are scanned in chunks so the complete matrices are never loaded into
memory.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import f as f_distribution
from scipy.stats import pearsonr, spearmanr


DEFAULT_GENES = tuple(f"CHD{index}" for index in range(1, 10))

PHASE_ORDER = [
    "early_prenatal",
    "mid_prenatal",
    "late_prenatal",
    "neonatal",
    "juvenile",
    "adult",
]

# These windows are a coarse biological alignment, not an exact age conversion.
PHASE_MAP = {
    "human": {
        "CS18": "early_prenatal",
        "CS19": "early_prenatal",
        "CS22": "early_prenatal",
        "9 wpc": "mid_prenatal",
        "11 wpc": "mid_prenatal",
        "17 wpc": "late_prenatal",
        "20 wpc": "late_prenatal",
        "newborn": "neonatal",
        "newborn (5 days)": "neonatal",
        "infant (6 months)": "juvenile",
        "infant (7 months)": "juvenile",
        "infant (9 months)": "juvenile",
        "toddler (2.8 years)": "juvenile",
        "toddler (3.5 years)": "juvenile",
        "adult (42 years)": "adult",
        "adult (44 years)": "adult",
        "adult (46 years)": "adult",
        "adult (52 years)": "adult",
    },
    "mouse": {
        "E10.5": "early_prenatal",
        "E11.5": "early_prenatal",
        "E12.5": "early_prenatal",
        "E13.5": "mid_prenatal",
        "E14.5": "mid_prenatal",
        "E15.5": "late_prenatal",
        "E17.5": "late_prenatal",
        "P0": "neonatal",
        "P4": "neonatal",
        "P7": "juvenile",
        "P14": "juvenile",
        "adult (9 weeks)": "adult",
    },
}

STAGE_ORDER = {
    "human": list(PHASE_MAP["human"]),
    "mouse": list(PHASE_MAP["mouse"]),
}

RESIDENT_CELL_TYPES = {
    "glioblast",
    "neuroblast (sensu Vertebrata)",
    "interneuron",
    "Purkinje cell",
    "macroglial cell",
    "oligodendrocyte",
    "microglial cell",
    "GABAergic neuron",
    "Bergmann glial cell",
    "glutamatergic neuron",
    "central nervous system macrophage",
    "cerebellar granule cell",
    "cerebellar granule cell precursor",
    "oligodendrocyte precursor cell",
    "committed oligodendrocyte precursor",
    "immature astrocyte",
    "progenitor cell",
    "unipolar brush cell",
    "ependymal cell",
    "brain vascular cell",
}

EXCLUDED_DEV_STATE_PREFIXES = (
    "erythroid",
    "meningeal",
    "mural/endoth",
    "noradrenergic",
    "parabrachial",
    "isth_N",
    "isthmic",
    "motorneuron",
    "MBO",
    "GABA_MB",
)


@dataclass(frozen=True)
class DatasetSpec:
    species: str
    path: Path
    replicate_column: str


@dataclass(frozen=True)
class GeneSpec:
    canonical_gene: str
    human_symbol: str
    mouse_symbol: str

    def symbol(self, species: str) -> str:
        if species == "human":
            return self.human_symbol
        if species == "mouse":
            return self.mouse_symbol
        raise ValueError(f"Unsupported species: {species}")


def default_mouse_symbol(human_symbol: str) -> str:
    """Apply the usual mouse symbol capitalization; use an ortholog map for exceptions."""
    symbol = human_symbol.strip()
    return symbol[:1].upper() + symbol[1:].lower()


def parse_gene_tokens(values: Iterable[str]) -> list[str]:
    genes = []
    for value in values:
        genes.extend(token.strip() for token in value.replace(",", " ").split())
    return list(dict.fromkeys(gene.upper() for gene in genes if gene))


def load_gene_specs(
    genes: list[str] | None,
    gene_file: Path | None,
    ortholog_map: Path | None,
) -> list[GeneSpec]:
    requested = parse_gene_tokens(genes or [])
    if gene_file is not None:
        requested.extend(
            parse_gene_tokens(
                line.split("#", 1)[0]
                for line in gene_file.read_text(encoding="utf-8-sig").splitlines()
            )
        )
        requested = list(dict.fromkeys(requested))

    mapping: dict[str, GeneSpec] = {}
    if ortholog_map is not None:
        separator = "\t" if ortholog_map.suffix.lower() in {".tsv", ".txt"} else ","
        table = pd.read_csv(ortholog_map, sep=separator, dtype=str)
        required = {"canonical_gene", "human_symbol", "mouse_symbol"}
        missing = sorted(required - set(table.columns))
        if missing:
            raise ValueError(f"Ortholog map is missing columns: {missing}")
        for row in table.itertuples(index=False):
            canonical = str(row.canonical_gene).strip().upper()
            if not canonical:
                continue
            if canonical in mapping:
                raise ValueError(f"Duplicate canonical_gene in ortholog map: {canonical}")
            mapping[canonical] = GeneSpec(
                canonical,
                str(row.human_symbol).strip(),
                str(row.mouse_symbol).strip(),
            )

    if not requested:
        requested = list(mapping) if mapping else list(DEFAULT_GENES)
    unknown = sorted(set(requested) - set(mapping)) if mapping else []
    if mapping and unknown:
        raise ValueError(f"Requested genes absent from ortholog map: {unknown}")
    specs = [
        mapping.get(gene, GeneSpec(gene, gene, default_mouse_symbol(gene)))
        for gene in requested
    ]
    if not specs:
        raise ValueError("No genes were requested")
    return specs


def _decode(values: np.ndarray) -> np.ndarray:
    return np.asarray(
        [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in values],
        dtype=object,
    )


def read_h5ad_column(group: h5py.Group, name: str) -> np.ndarray:
    """Read a dense or categorical AnnData dataframe column."""
    node = group[name]
    if isinstance(node, h5py.Group):
        if "categories" not in node or "codes" not in node:
            raise ValueError(f"Unsupported encoded column: {group.name}/{name}")
        categories = _decode(node["categories"][:])
        codes = node["codes"][:]
        result = np.full(codes.shape, "", dtype=object)
        valid = codes >= 0
        result[valid] = categories[codes[valid]]
        return result
    values = node[:]
    if values.dtype.kind in {"S", "O", "U"}:
        return _decode(values)
    return values


def find_gene_indices(
    handle: h5py.File,
    species: str,
    gene_specs: list[GeneSpec],
) -> tuple[dict[str, list[int]], list[dict[str, str]]]:
    symbols = read_h5ad_column(handle["var"], "feature_name")
    normalized_lookup: dict[str, list[int]] = {}
    for index, symbol_value in enumerate(symbols):
        normalized_lookup.setdefault(str(symbol_value).upper(), []).append(index)
    result: dict[str, list[int]] = {}
    missing = []
    for gene_spec in gene_specs:
        canonical = gene_spec.canonical_gene
        symbol = gene_spec.symbol(species)
        hits = np.flatnonzero(symbols == symbol)
        if len(hits) == 0:
            hits = np.asarray(normalized_lookup.get(symbol.upper(), []), dtype=int)
        if len(hits) == 0:
            missing.append(
                {
                    "canonical_gene": canonical,
                    "species": species,
                    "requested_symbol": symbol,
                    "reason": "not_found",
                }
            )
            continue
        result[canonical] = [int(index) for index in hits]
    return result, missing


def is_resident_label(label: str, resolution: str) -> bool:
    if resolution == "cell_type":
        return label in RESIDENT_CELL_TYPES
    return bool(label) and not label.startswith(EXCLUDED_DEV_STATE_PREFIXES)


def extract_target_counts(
    matrix: h5py.Group,
    gene_indices: dict[str, list[int]],
    n_cells: int,
    chunk_nnz: int,
) -> dict[str, np.ndarray]:
    """Extract selected columns from an on-disk CSR matrix by streaming its NNZ arrays."""
    shape = tuple(int(value) for value in matrix.attrs["shape"])
    if shape[0] != n_cells:
        raise ValueError(f"X has {shape[0]} rows but obs has {n_cells}")
    if matrix.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError("Only CSR-encoded H5AD X matrices are supported")

    indptr = matrix["indptr"][:]
    indices = matrix["indices"]
    data = matrix["data"]
    targets = np.asarray(
        [index for gene_features in gene_indices.values() for index in gene_features],
        dtype=indices.dtype,
    )
    target_to_name = {
        index: name
        for name, gene_features in gene_indices.items()
        for index in gene_features
    }
    output = {name: np.zeros(n_cells, dtype=np.float64) for name in gene_indices}

    for start in range(0, len(indices), chunk_nnz):
        end = min(start + chunk_nnz, len(indices))
        index_chunk = indices[start:end]
        mask = np.isin(index_chunk, targets)
        if not np.any(mask):
            continue
        local_positions = np.flatnonzero(mask)
        global_positions = start + local_positions
        rows = np.searchsorted(indptr, global_positions, side="right") - 1
        values = data[start:end][local_positions]
        matched_indices = index_chunk[local_positions]
        for target in targets:
            selected = matched_indices == target
            if np.any(selected):
                np.add.at(
                    output[target_to_name[int(target)]],
                    rows[selected],
                    values[selected],
                )
    return output


def read_dataset(
    spec: DatasetSpec,
    gene_specs: list[GeneSpec],
    chunk_nnz: int,
) -> tuple[pd.DataFrame, dict, list[dict[str, str]]]:
    with h5py.File(spec.path, "r") as handle:
        obs = handle["obs"]
        required = {
            "author_stage",
            "donor_id",
            "batch",
            "cell_type",
            "dev_state",
            "tissue",
            "sex",
            "assay",
            "size_factor",
        }
        if spec.replicate_column not in obs:
            raise ValueError(f"{spec.replicate_column} is absent from {spec.path}")
        missing = sorted(required - set(obs.keys()))
        if missing:
            raise ValueError(f"Missing required obs columns in {spec.path}: {missing}")

        metadata = pd.DataFrame(
            {
                "stage": read_h5ad_column(obs, "author_stage"),
                "donor_id": read_h5ad_column(obs, "donor_id"),
                "replicate": read_h5ad_column(obs, spec.replicate_column),
                "batch": read_h5ad_column(obs, "batch"),
                "cell_type": read_h5ad_column(obs, "cell_type"),
                "dev_state": read_h5ad_column(obs, "dev_state"),
                "tissue": read_h5ad_column(obs, "tissue"),
                "sex": read_h5ad_column(obs, "sex"),
                "assay": read_h5ad_column(obs, "assay"),
                "library_size": read_h5ad_column(obs, "size_factor").astype(float),
            }
        )
        metadata["species"] = spec.species
        metadata["phase"] = metadata["stage"].map(PHASE_MAP[spec.species])
        if metadata["phase"].isna().any():
            unknown = sorted(metadata.loc[metadata["phase"].isna(), "stage"].unique())
            raise ValueError(f"Unmapped {spec.species} stages: {unknown}")

        gene_indices, missing_genes = find_gene_indices(handle, spec.species, gene_specs)
        gene_counts = extract_target_counts(
            handle["X"], gene_indices, len(metadata), chunk_nnz=chunk_nnz
        )
        for gene, counts in gene_counts.items():
            metadata[f"{gene}_count"] = counts

        matrix_shape = [int(value) for value in handle["X"].attrs["shape"]]
        qc = {
            "species": spec.species,
            "file": str(spec.path),
            "cells": len(metadata),
            "features": matrix_shape[1],
            "replicate_column": spec.replicate_column,
            "replicates": int(metadata["replicate"].nunique()),
            "stages": sorted(metadata["stage"].unique().tolist()),
            "tissues": sorted(metadata["tissue"].unique().tolist()),
            "gene_indices": gene_indices,
            "gene_symbols": {
                gene_spec.canonical_gene: gene_spec.symbol(spec.species)
                for gene_spec in gene_specs
                if gene_spec.canonical_gene in gene_indices
            },
            "library_size_median": float(metadata["library_size"].median()),
        }
    return metadata, qc, missing_genes


def read_dataset_pseudobulk(
    spec: DatasetSpec,
    gene_specs: list[GeneSpec],
    resolutions: list[str],
    chunk_nnz: int,
) -> tuple[pd.DataFrame, dict, list[dict[str, str]]]:
    """Aggregate many genes directly from on-disk CSR counts without dense cell columns."""
    with h5py.File(spec.path, "r") as handle:
        obs = handle["obs"]
        required = {
            "author_stage",
            "donor_id",
            "batch",
            "cell_type",
            "dev_state",
            "tissue",
            "sex",
            "assay",
            "size_factor",
            spec.replicate_column,
            *resolutions,
        }
        missing_columns = sorted(required - set(obs.keys()))
        if missing_columns:
            raise ValueError(f"Missing required obs columns in {spec.path}: {missing_columns}")

        metadata = pd.DataFrame(
            {
                "stage": read_h5ad_column(obs, "author_stage"),
                "donor_id": read_h5ad_column(obs, "donor_id"),
                "replicate": read_h5ad_column(obs, spec.replicate_column),
                "library_size": read_h5ad_column(obs, "size_factor").astype(float),
                "tissue": read_h5ad_column(obs, "tissue"),
                **{
                    resolution: read_h5ad_column(obs, resolution)
                    for resolution in resolutions
                },
            }
        )
        metadata["phase"] = metadata["stage"].map(PHASE_MAP[spec.species])
        if metadata["phase"].isna().any():
            unknown = sorted(metadata.loc[metadata["phase"].isna(), "stage"].unique())
            raise ValueError(f"Unmapped {spec.species} stages: {unknown}")

        gene_indices, missing_genes = find_gene_indices(handle, spec.species, gene_specs)
        retained_genes = [
            gene_spec.canonical_gene
            for gene_spec in gene_specs
            if gene_spec.canonical_gene in gene_indices
        ]
        gene_rank = {gene: index for index, gene in enumerate(retained_genes)}
        feature_to_gene = np.full(
            int(handle["X"].attrs["shape"][1]),
            -1,
            dtype=np.int32,
        )
        for gene, feature_indices in gene_indices.items():
            feature_to_gene[feature_indices] = gene_rank[gene]

        aggregators = {}
        for resolution in resolutions:
            labels = metadata[resolution].astype(str)
            keep = labels.map(lambda value: is_resident_label(value, resolution)).to_numpy()
            if "analysis_include" in obs:
                keep &= read_h5ad_column(obs, "analysis_include").astype(bool)
            key_columns = ["replicate", "donor_id", "stage", "phase"]
            keys = metadata.loc[keep, key_columns].copy()
            keys["resolution"] = resolution
            keys["cell_label"] = labels.loc[keep].to_numpy()
            unique_index = pd.MultiIndex.from_frame(keys).unique()
            group_lookup = pd.Series(
                np.arange(len(unique_index), dtype=np.int32),
                index=unique_index,
            )
            kept_index = pd.MultiIndex.from_frame(keys)
            kept_codes = group_lookup.loc[kept_index].to_numpy(np.int32)
            group_codes = np.full(len(metadata), -1, dtype=np.int32)
            group_codes[np.flatnonzero(keep)] = kept_codes
            base = unique_index.to_frame(index=False)
            base.insert(0, "species", spec.species)
            base["n_cells"] = np.bincount(kept_codes, minlength=len(base))
            base["library_size"] = np.bincount(
                kept_codes,
                weights=metadata.loc[keep, "library_size"].to_numpy(float),
                minlength=len(base),
            )
            shape = (len(base), len(retained_genes))
            aggregators[resolution] = {
                "base": base,
                "group_codes": group_codes,
                "counts": np.zeros(shape, dtype=np.float64),
                "detected": np.zeros(shape, dtype=np.int64),
            }

        matrix = handle["X"]
        if matrix.attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("Only CSR-encoded H5AD X matrices are supported")
        indptr = matrix["indptr"][:]
        indices = matrix["indices"]
        values = matrix["data"]
        for start in range(0, len(indices), chunk_nnz):
            end = min(start + chunk_nnz, len(indices))
            feature_indices = indices[start:end]
            genes = feature_to_gene[feature_indices]
            selected = genes >= 0
            if not np.any(selected):
                continue
            local_positions = np.flatnonzero(selected)
            global_positions = start + local_positions
            rows = np.searchsorted(indptr, global_positions, side="right") - 1
            selected_genes = genes[local_positions]
            selected_values = values[start:end][local_positions]
            for aggregator in aggregators.values():
                groups = aggregator["group_codes"][rows]
                valid = groups >= 0
                flat = groups[valid].astype(np.int64) * len(retained_genes) + selected_genes[valid]
                np.add.at(aggregator["counts"].ravel(), flat, selected_values[valid])
                np.add.at(aggregator["detected"].ravel(), flat, 1)

        tables = []
        for aggregator in aggregators.values():
            base = aggregator["base"]
            n_groups = len(base)
            table = base.loc[base.index.repeat(len(retained_genes))].reset_index(drop=True)
            table["gene"] = np.tile(retained_genes, n_groups)
            table["gene_count"] = aggregator["counts"].ravel()
            table["detected_cells"] = aggregator["detected"].ravel()
            table["cpm"] = np.where(
                table["library_size"] > 0,
                table["gene_count"] / table["library_size"] * 1_000_000,
                np.nan,
            )
            table["detection_fraction"] = table["detected_cells"] / table["n_cells"]
            tables.append(table)

        matrix_shape = [int(value) for value in matrix.attrs["shape"]]
        qc = {
            "species": spec.species,
            "file": str(spec.path),
            "cells": len(metadata),
            "features": matrix_shape[1],
            "replicate_column": spec.replicate_column,
            "replicates": int(metadata["replicate"].nunique()),
            "stages": sorted(metadata["stage"].unique().tolist()),
            "tissues": sorted(metadata["tissue"].unique().tolist()),
            "genes_found": len(retained_genes),
            "genes_missing": len(missing_genes),
            "library_size_median": float(metadata["library_size"].median()),
        }
    return pd.concat(tables, ignore_index=True), qc, missing_genes


def make_pseudobulk(
    metadata: pd.DataFrame,
    resolution: str,
    genes: list[str],
) -> pd.DataFrame:
    label = metadata[resolution].astype(str)
    keep = label.map(lambda value: is_resident_label(value, resolution))
    data = metadata.loc[keep].copy()
    data["resolution"] = resolution
    data["cell_label"] = data[resolution].astype(str)

    keys = [
        "species",
        "replicate",
        "donor_id",
        "stage",
        "phase",
        "resolution",
        "cell_label",
    ]
    grouped = data.groupby(keys, observed=True, sort=False)
    base = grouped.agg(
        n_cells=("library_size", "size"),
        library_size=("library_size", "sum"),
    ).reset_index()

    rows = []
    for gene in genes:
        gene_stats = grouped[f"{gene}_count"].agg(
            gene_count="sum",
            detected_cells=lambda values: int(np.count_nonzero(values)),
        ).reset_index()
        gene_stats["gene"] = gene
        rows.append(gene_stats)
    gene_table = pd.concat(rows, ignore_index=True)
    result = gene_table.merge(base, on=keys, validate="many_to_one")
    result["cpm"] = np.where(
        result["library_size"] > 0,
        result["gene_count"] / result["library_size"] * 1_000_000,
        np.nan,
    )
    result["detection_fraction"] = result["detected_cells"] / result["n_cells"]
    return result


def summarize_pseudobulk(pseudobulk: pd.DataFrame, by: str) -> pd.DataFrame:
    keys = ["species", "resolution", "cell_label", "gene", by]
    result = (
        pseudobulk.groupby(keys, observed=True)
        .agg(
            n_replicates=("replicate", "nunique"),
            n_cells=("n_cells", "sum"),
            gene_count=("gene_count", "sum"),
            library_size=("library_size", "sum"),
            median_cpm=("cpm", "median"),
            mean_cpm=("cpm", "mean"),
            median_detection_fraction=("detection_fraction", "median"),
        )
        .reset_index()
    )
    result["pooled_cpm"] = np.where(
        result["library_size"] > 0,
        result["gene_count"] / result["library_size"] * 1_000_000,
        np.nan,
    )
    return result


def safe_correlation(x: np.ndarray, y: np.ndarray, method: str) -> tuple[float, float]:
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return math.nan, math.nan
    result = spearmanr(x, y) if method == "spearman" else pearsonr(x, y)
    return float(result.statistic), float(result.pvalue)


def bootstrap_spearman(
    human_groups: list[np.ndarray],
    mouse_groups: list[np.ndarray],
    n_bootstrap: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    if n_bootstrap <= 0:
        return math.nan, math.nan
    values = []
    for _ in range(n_bootstrap):
        human = np.asarray(
            [np.median(rng.choice(group, size=len(group), replace=True)) for group in human_groups]
        )
        mouse = np.asarray(
            [np.median(rng.choice(group, size=len(group), replace=True)) for group in mouse_groups]
        )
        correlation, _ = safe_correlation(np.log1p(human), np.log1p(mouse), "spearman")
        if np.isfinite(correlation):
            values.append(correlation)
    if not values:
        return math.nan, math.nan
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def classify_similarity(
    spearman: float,
    direction_agreement: float,
    ci_low: float,
    ci_high: float,
) -> str:
    if not np.isfinite(spearman):
        return "insufficient"
    if spearman >= 0.7 and direction_agreement >= 2 / 3:
        return "similar_supported" if ci_low > 0 else "similar_suggestive"
    if spearman <= -0.3 and direction_agreement <= 1 / 3:
        return "different_supported" if ci_high < 0 else "different_suggestive"
    return "mixed"


def bh_adjust(values: pd.Series) -> pd.Series:
    result = pd.Series(np.nan, index=values.index, dtype=float)
    valid = values.dropna().astype(float)
    if valid.empty:
        return result
    order = np.argsort(valid.to_numpy())
    ranked = valid.to_numpy()[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)
    result.loc[valid.index[order]] = adjusted
    return result


def nested_phase_interaction_test(
    group: pd.DataFrame,
    phases: list[str],
) -> tuple[float, float, int, int, float]:
    """Test whether developmental phase effects differ by species.

    The reduced model is ``log1p(CPM) ~ species + phase`` and the full model
    adds ``species:phase`` interactions. Each row is a donor/sample pseudobulk.
    """
    data = group.loc[group["phase"].isin(phases), ["species", "phase", "cpm"]].dropna()
    y = np.log1p(data["cpm"].to_numpy(float))
    species = (data["species"].to_numpy() == "mouse").astype(float)
    phase = pd.Categorical(data["phase"], categories=phases, ordered=True)
    phase_codes = phase.codes
    phase_terms = np.column_stack(
        [(phase_codes == index).astype(float) for index in range(1, len(phases))]
    )
    reduced = np.column_stack([np.ones(len(data)), species, phase_terms])
    interaction_terms = phase_terms * species[:, None]
    full = np.column_stack([reduced, interaction_terms])
    if len(y) <= full.shape[1]:
        return math.nan, math.nan, 0, 0, math.nan

    reduced_fit = np.linalg.lstsq(reduced, y, rcond=None)[0]
    full_fit = np.linalg.lstsq(full, y, rcond=None)[0]
    reduced_rss = float(np.sum((y - reduced @ reduced_fit) ** 2))
    full_rss = float(np.sum((y - full @ full_fit) ** 2))
    numerator_df = full.shape[1] - reduced.shape[1]
    denominator_df = len(y) - full.shape[1]
    if numerator_df <= 0 or denominator_df <= 0 or full_rss <= 0:
        return math.nan, math.nan, numerator_df, denominator_df, math.nan
    improvement = max(reduced_rss - full_rss, 0.0)
    statistic = (improvement / numerator_df) / (full_rss / denominator_df)
    pvalue = float(f_distribution.sf(statistic, numerator_df, denominator_df))
    partial_r2 = improvement / reduced_rss if reduced_rss > 0 else math.nan
    return float(statistic), pvalue, numerator_df, denominator_df, float(partial_r2)


def calculate_descriptive_divergence_score(
    similarity: pd.DataFrame, n_phases: int,
) -> pd.Series:
    """Sum four 0--1 components, preserving raw z-RMSE and missing values."""
    return (
        (1 - similarity["spearman_rho"].clip(-1, 1)) / 2
        + similarity["z_rmse"] / 2
        + (1 - similarity["direction_agreement"])
        + similarity["peak_phase_distance"] / max(n_phases - 1, 1)
    )


def compare_trajectories(
    pseudobulk: pd.DataFrame,
    min_cells: int,
    min_replicates: int,
    min_common_phases: int,
    min_total_gene_count: int,
    min_detected_cells: int,
    n_bootstrap: int,
    seed: int,
) -> pd.DataFrame:
    filtered = pseudobulk.loc[pseudobulk["n_cells"] >= min_cells].copy()
    common_labels = (
        filtered.groupby(["resolution", "cell_label"], observed=True)["species"]
        .nunique()
        .loc[lambda values: values == 2]
        .index
    )
    filtered = filtered.set_index(["resolution", "cell_label"]).loc[common_labels].reset_index()
    rng = np.random.default_rng(seed)
    rows = []

    for (resolution, label, gene), group in filtered.groupby(
        ["resolution", "cell_label", "gene"], observed=True
    ):
        available: dict[str, dict[str, np.ndarray]] = {}
        for species, species_group in group.groupby("species", observed=True):
            available[species] = {}
            for phase, phase_group in species_group.groupby("phase", observed=True):
                values = phase_group["cpm"].dropna().to_numpy(float)
                if len(values) >= min_replicates:
                    available[species][phase] = values
        phases = [
            phase
            for phase in PHASE_ORDER
            if phase in available.get("human", {}) and phase in available.get("mouse", {})
        ]
        if len(phases) < min_common_phases:
            continue
        evidence = {}
        sufficient_expression = True
        for species in ("human", "mouse"):
            species_evidence = group.loc[
                (group["species"] == species) & group["phase"].isin(phases)
            ]
            evidence[f"{species}_total_gene_count"] = int(
                species_evidence["gene_count"].sum()
            )
            evidence[f"{species}_detected_cells"] = int(
                species_evidence["detected_cells"].sum()
            )
            if (
                evidence[f"{species}_total_gene_count"] < min_total_gene_count
                or evidence[f"{species}_detected_cells"] < min_detected_cells
            ):
                sufficient_expression = False
        if not sufficient_expression:
            continue

        human_groups = [available["human"][phase] for phase in phases]
        mouse_groups = [available["mouse"][phase] for phase in phases]
        human = np.asarray([np.median(values) for values in human_groups])
        mouse = np.asarray([np.median(values) for values in mouse_groups])
        human_log = np.log1p(human)
        mouse_log = np.log1p(mouse)
        spearman, spearman_p = safe_correlation(human_log, mouse_log, "spearman")
        pearson, pearson_p = safe_correlation(human_log, mouse_log, "pearson")

        human_z = (
            (human_log - human_log.mean()) / human_log.std(ddof=0)
            if np.ptp(human_log) > 0
            else np.zeros_like(human_log)
        )
        mouse_z = (
            (mouse_log - mouse_log.mean()) / mouse_log.std(ddof=0)
            if np.ptp(mouse_log) > 0
            else np.zeros_like(mouse_log)
        )
        human_directions = np.sign(np.diff(human_log))
        mouse_directions = np.sign(np.diff(mouse_log))
        direction_agreement = float(np.mean(human_directions == mouse_directions))
        ci_low, ci_high = bootstrap_spearman(
            human_groups, mouse_groups, n_bootstrap=n_bootstrap, rng=rng
        )
        interaction_f, interaction_p, interaction_df1, interaction_df2, interaction_r2 = (
            nested_phase_interaction_test(group, phases)
        )

        human_peak = int(np.argmax(human))
        mouse_peak = int(np.argmax(mouse))
        rows.append(
            {
                "resolution": resolution,
                "cell_label": label,
                "gene": gene,
                "n_common_phases": len(phases),
                "common_phases": "|".join(phases),
                **evidence,
                "spearman_rho": spearman,
                "spearman_p": spearman_p,
                "spearman_bootstrap_ci_low": ci_low,
                "spearman_bootstrap_ci_high": ci_high,
                "pearson_r": pearson,
                "pearson_p": pearson_p,
                "z_rmse": float(np.sqrt(np.mean((human_z - mouse_z) ** 2))),
                "direction_agreement": direction_agreement,
                "human_peak_phase": phases[human_peak],
                "mouse_peak_phase": phases[mouse_peak],
                "peak_phase_distance": abs(human_peak - mouse_peak),
                "interaction_f": interaction_f,
                "interaction_df1": interaction_df1,
                "interaction_df2": interaction_df2,
                "interaction_p": interaction_p,
                "interaction_partial_r2": interaction_r2,
                "similarity_class": classify_similarity(
                    spearman, direction_agreement, ci_low, ci_high
                ),
            }
        )
    result = pd.DataFrame(rows)
    if not result.empty:
        result["spearman_fdr"] = result.groupby(
            ["resolution", "gene"], observed=True
        )["spearman_p"].transform(bh_adjust)
        result["pearson_fdr"] = result.groupby(
            ["resolution", "gene"], observed=True
        )["pearson_p"].transform(bh_adjust)
        result["interaction_fdr_global"] = result.groupby(
            "resolution", observed=True
        )["interaction_p"].transform(bh_adjust)
        result["interaction_fdr_gene"] = result.groupby(
            ["resolution", "gene"], observed=True
        )["interaction_p"].transform(bh_adjust)
        result["difference_significance"] = np.select(
            [
                result["interaction_fdr_global"] < 0.05,
                result["interaction_p"] < 0.05,
            ],
            ["significant", "suggestive"],
            default="not_significant",
        )
        safe_fdr = result["interaction_fdr_global"].clip(lower=np.finfo(float).tiny)
        result["difference_priority_score"] = (
            -np.log10(safe_fdr) * result["interaction_partial_r2"].fillna(0)
        )
        significance_rank = result["difference_significance"].map(
            {"significant": 0, "suggestive": 1, "not_significant": 2}
        )
        result["_significance_rank"] = significance_rank
        result = result.sort_values(
            [
                "_significance_rank",
                "interaction_fdr_global",
                "interaction_partial_r2",
            ],
            ascending=[True, True, False],
        ).drop(columns="_significance_rank").reset_index(drop=True)
    return result


def rank_genes(similarity: pd.DataFrame) -> pd.DataFrame:
    if similarity.empty:
        return pd.DataFrame()
    ranked = (
        similarity.groupby(["resolution", "gene"], observed=True)
        .agg(
            n_tested_cell_labels=("cell_label", "size"),
            n_significant_differences=(
                "difference_significance",
                lambda values: int(np.sum(values == "significant")),
            ),
            n_suggestive_differences=(
                "difference_significance",
                lambda values: int(np.sum(values == "suggestive")),
            ),
            min_interaction_fdr=("interaction_fdr_global", "min"),
            max_interaction_partial_r2=("interaction_partial_r2", "max"),
            mean_interaction_partial_r2=("interaction_partial_r2", "mean"),
            median_spearman_rho=("spearman_rho", "median"),
            max_difference_priority_score=("difference_priority_score", "max"),
        )
        .reset_index()
    )
    ranked["gene_difference_score"] = (
        ranked["n_significant_differences"] * 100
        + ranked["n_suggestive_differences"] * 10
        + ranked["max_difference_priority_score"]
    )
    return ranked.sort_values(
        [
            "resolution",
            "gene_difference_score",
            "min_interaction_fdr",
            "max_interaction_partial_r2",
        ],
        ascending=[True, False, True, False],
    ).reset_index(drop=True)


def phase_summary_for_plot(pseudobulk: pd.DataFrame, min_cells: int) -> pd.DataFrame:
    data = pseudobulk.loc[pseudobulk["n_cells"] >= min_cells].copy()
    summary = summarize_pseudobulk(data, "phase")
    summary["phase"] = pd.Categorical(summary["phase"], PHASE_ORDER, ordered=True)
    return summary.sort_values(["resolution", "cell_label", "gene", "species", "phase"])


def plot_similarity_heatmaps(similarity: pd.DataFrame, output_dir: Path) -> None:
    if similarity.empty:
        return
    for resolution, group in similarity.groupby("resolution", observed=True):
        table = group.pivot(index="cell_label", columns="gene", values="spearman_rho")
        table = table.sort_values(list(table.columns), ascending=False)
        height = max(5.0, 0.35 * len(table) + 1.5)
        fig, ax = plt.subplots(figsize=(6.5, height))
        image = ax.imshow(table.to_numpy(), aspect="auto", cmap="coolwarm", vmin=-1, vmax=1)
        ax.set_xticks(range(len(table.columns)), table.columns)
        ax.set_yticks(range(len(table.index)), table.index)
        for row in range(len(table.index)):
            for column in range(len(table.columns)):
                value = table.iloc[row, column]
                text = "NA" if pd.isna(value) else f"{value:.2f}"
                ax.text(column, row, text, ha="center", va="center", fontsize=8)
        ax.set_title(f"Human-mouse developmental trajectory similarity ({resolution})")
        ax.set_xlabel("Gene")
        ax.set_ylabel("Cell type/state")
        fig.colorbar(image, ax=ax, label="Spearman rho")
        fig.tight_layout()
        fig.savefig(output_dir / f"trajectory_similarity_{resolution}.png", dpi=180)
        plt.close(fig)


def plot_difference_heatmaps(similarity: pd.DataFrame, output_dir: Path) -> None:
    if similarity.empty:
        return
    for resolution, group in similarity.groupby("resolution", observed=True):
        effect = group.pivot(
            index="cell_label",
            columns="gene",
            values="interaction_partial_r2",
        )
        fdr = group.pivot(
            index="cell_label",
            columns="gene",
            values="interaction_fdr_global",
        ).reindex(index=effect.index, columns=effect.columns)
        effect = effect.loc[effect.max(axis=1).sort_values(ascending=False).index]
        fdr = fdr.reindex(index=effect.index)
        width = max(7.0, 0.7 * len(effect.columns) + 3)
        height = max(5.0, 0.35 * len(effect.index) + 1.5)
        fig, ax = plt.subplots(figsize=(width, height))
        image = ax.imshow(
            effect.to_numpy(),
            aspect="auto",
            cmap="magma",
            vmin=0,
            vmax=max(0.5, float(np.nanmax(effect.to_numpy()))),
        )
        ax.set_xticks(range(len(effect.columns)), effect.columns)
        ax.set_yticks(range(len(effect.index)), effect.index)
        for row in range(len(effect.index)):
            for column in range(len(effect.columns)):
                value = effect.iloc[row, column]
                qvalue = fdr.iloc[row, column]
                if pd.isna(value):
                    text = "NA"
                else:
                    marker = "**" if qvalue < 0.01 else ("*" if qvalue < 0.05 else "")
                    text = f"{value:.2f}{marker}"
                ax.text(column, row, text, ha="center", va="center", fontsize=7)
        ax.set_title(f"Species-by-development interaction effect ({resolution})")
        ax.set_xlabel("Gene")
        ax.set_ylabel("Cell type/state")
        fig.colorbar(image, ax=ax, label="Partial R²")
        fig.tight_layout()
        fig.savefig(output_dir / f"trajectory_difference_{resolution}.png", dpi=180)
        plt.close(fig)


def plot_gene_ranking(gene_ranking: pd.DataFrame, output_dir: Path) -> None:
    if gene_ranking.empty:
        return
    for resolution, group in gene_ranking.groupby("resolution", observed=True):
        group = group.sort_values("gene_difference_score")
        fig, ax = plt.subplots(figsize=(8, max(4.5, 0.45 * len(group) + 1.5)))
        colors = np.where(group["n_significant_differences"] > 0, "#B11F4B", "#919191")
        ax.barh(group["gene"], group["gene_difference_score"], color=colors)
        for row, (_, item) in enumerate(group.iterrows()):
            ax.text(
                item["gene_difference_score"],
                row,
                (
                    f"  sig={int(item['n_significant_differences'])}, "
                    f"sugg={int(item['n_suggestive_differences'])}"
                ),
                va="center",
                fontsize=8,
            )
        ax.set_title(f"Genes ranked by cross-species trajectory difference ({resolution})")
        ax.set_xlabel("Screening score (significance count + interaction effect)")
        ax.set_ylabel("Gene")
        ax.grid(axis="x", alpha=0.2)
        fig.tight_layout()
        fig.savefig(output_dir / f"gene_difference_ranking_{resolution}.png", dpi=180)
        plt.close(fig)


def plot_exact_stage_heatmaps(
    exact_summary: pd.DataFrame,
    output_dir: Path,
    min_cells: int,
) -> None:
    data = exact_summary.loc[exact_summary["n_cells"] >= min_cells].copy()
    for (species, resolution, gene), group in data.groupby(
        ["species", "resolution", "gene"], observed=True
    ):
        stages = [stage for stage in STAGE_ORDER[species] if stage in set(group["stage"])]
        table = group.pivot(index="cell_label", columns="stage", values="pooled_cpm")
        table = table.reindex(columns=stages)
        table = table.loc[table.notna().sum(axis=1).sort_values(ascending=False).index]
        if table.empty:
            continue
        values = np.log1p(table.to_numpy())
        width = max(9.0, 0.65 * len(stages) + 4)
        height = max(5.0, 0.30 * len(table) + 2)
        fig, ax = plt.subplots(figsize=(width, height))
        image = ax.imshow(values, aspect="auto", cmap="viridis")
        ax.set_xticks(range(len(stages)), stages, rotation=45, ha="right")
        ax.set_yticks(range(len(table.index)), table.index)
        ax.set_title(f"{gene} exact-stage expression: {species} ({resolution})")
        ax.set_xlabel("Author-reported developmental stage")
        ax.set_ylabel("Cell type/state")
        fig.colorbar(image, ax=ax, label="log1p pooled CPM")
        fig.tight_layout()
        fig.savefig(
            output_dir / f"{gene}_{species}_{resolution}_exact_stage_heatmap.png",
            dpi=180,
        )
        plt.close(fig)


def plot_trajectory_pages(
    phase_summary: pd.DataFrame,
    similarity: pd.DataFrame,
    output_dir: Path,
) -> None:
    colors = {"human": "#B11F4B", "mouse": "#0078D4"}
    for resolution in sorted(phase_summary["resolution"].unique()):
        resolution_data = phase_summary.loc[phase_summary["resolution"] == resolution]
        for gene in sorted(resolution_data["gene"].unique()):
            gene_data = resolution_data.loc[resolution_data["gene"] == gene]
            labels = sorted(
                label
                for label, group in gene_data.groupby("cell_label", observed=True)
                if group["species"].nunique() == 2
            )
            if not labels:
                continue
            output = output_dir / f"{gene}_{resolution}_aligned_trajectories.pdf"
            with PdfPages(output) as pdf:
                for page_start in range(0, len(labels), 12):
                    page_labels = labels[page_start : page_start + 12]
                    fig, axes = plt.subplots(3, 4, figsize=(14, 10), sharex=True)
                    axes = axes.ravel()
                    for ax, label in zip(axes, page_labels):
                        subset = gene_data.loc[gene_data["cell_label"] == label]
                        for species in ["human", "mouse"]:
                            line = subset.loc[subset["species"] == species].sort_values("phase")
                            x = [PHASE_ORDER.index(str(phase)) for phase in line["phase"]]
                            ax.plot(
                                x,
                                np.log1p(line["median_cpm"]),
                                marker="o",
                                color=colors[species],
                                label=species,
                            )
                        match = similarity.loc[
                            (similarity["resolution"] == resolution)
                            & (similarity["cell_label"] == label)
                            & (similarity["gene"] == gene)
                        ]
                        suffix = ""
                        if not match.empty:
                            suffix = f"\nrho={match.iloc[0]['spearman_rho']:.2f}"
                        ax.set_title(f"{label}{suffix}", fontsize=9)
                        ax.grid(alpha=0.2)
                    for ax in axes[len(page_labels) :]:
                        ax.axis("off")
                    for ax in axes[-4:]:
                        ax.set_xticks(range(len(PHASE_ORDER)))
                        ax.set_xticklabels(PHASE_ORDER, rotation=45, ha="right", fontsize=7)
                    axes[0].legend(frameon=False, fontsize=8)
                    fig.supylabel("log1p donor-median CPM")
                    fig.suptitle(
                        f"{gene}: aligned human-mouse trajectories ({resolution})",
                        fontsize=14,
                    )
                    fig.tight_layout(rect=(0.02, 0.02, 1, 0.96))
                    pdf.savefig(fig)
                    plt.close(fig)


def write_methods(
    output_dir: Path,
    specs: Iterable[DatasetSpec],
    gene_specs: list[GeneSpec],
    args: argparse.Namespace,
) -> None:
    lines = [
        "# Human-mouse cerebellar gene trajectory analysis",
        "",
        "## Inputs",
    ]
    lines.extend(f"- {spec.species}: `{spec.path}`" for spec in specs)
    lines.extend(
        [
            f"- Genes: {', '.join(gene.canonical_gene for gene in gene_specs)}",
            "",
            "## Analysis unit",
            "",
            "Raw UMI counts were aggregated by species, biological replicate, exact age,",
            "and cell type/state. CPM was calculated from the summed target-gene UMI",
            "count divided by the summed per-cell `size_factor`, which was verified to",
            "track total UMI counts in these CELLxGENE files. Individual nuclei were not",
            "treated as independent biological replicates.",
            "",
            "## Cross-species alignment",
            "",
            "Exact ages were retained for within-species output. Cross-species similarity",
            "used six coarse windows: early_prenatal, mid_prenatal, late_prenatal,",
            "neonatal, juvenile, and adult. This is a heuristic biological alignment,",
            "not a claim of exact chronological equivalence.",
            "",
            "For every shared cell label and gene, donor-median CPM values were compared",
            "after log1p transformation. Outputs include Spearman and Pearson",
            "correlations, z-score RMSE, adjacent-window direction agreement, peak-window",
            "distance, and a donor bootstrap confidence interval for Spearman rho.",
            "",
            "## Differential trajectory test",
            "",
            "For each gene and shared cell type/state, a nested donor-level linear-model",
            "F test compares `log1p(CPM) ~ species + phase` with a full model that adds",
            "`species:phase`. The interaction tests whether trajectory shape differs",
            "between species after allowing an overall species expression offset. BH-FDR",
            "is calculated globally across all tested genes and cell labels within each",
            "annotation resolution; gene-wise FDR is also reported for exploration.",
            "The global FDR is the primary significance column.",
            "",
            "## Filters",
            "",
            f"- Minimum nuclei per donor-level pseudobulk: {args.min_cells}",
            f"- Minimum replicates per aligned phase: {args.min_replicates}",
            f"- Minimum shared phases per trajectory comparison: {args.min_common_phases}",
            f"- Minimum target-gene UMI count per species/trajectory: {args.min_total_gene_count}",
            f"- Minimum detected nuclei per species/trajectory: {args.min_detected_cells}",
            f"- Bootstrap iterations: {args.bootstrap}",
            "- Non-neural contaminating/peripheral labels were excluded; resident neural,",
            "  glial, microglial/macrophage, ependymal, and brain vascular labels were retained.",
            "",
            "## Interpretation",
            "",
            "A similar UMAP location is not used as trajectory evidence. Correlations are",
            "descriptive and should be interpreted with detection fraction, replicate",
            "coverage, chemistry, tissue subregion, and bootstrap uncertainty.",
        ]
    )
    (output_dir / "METHODS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--human",
        type=Path,
        default=script_dir / "snRNA-seq data for human cerebella from 9-12 developmental stages.h5ad",
    )
    parser.add_argument(
        "--mouse",
        type=Path,
        default=script_dir / "snRNA-seq data for mouse cerebella from 9-12 developmental stages.h5ad",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=script_dir / "human_mouse_gene_trajectory",
    )
    parser.add_argument(
        "--genes",
        nargs="+",
        help="Canonical human gene symbols, separated by spaces or commas. Default: CHD1-CHD9.",
    )
    parser.add_argument(
        "--gene-file",
        type=Path,
        help="UTF-8 text file with one or more canonical human gene symbols per line.",
    )
    parser.add_argument(
        "--ortholog-map",
        type=Path,
        help=(
            "CSV/TSV with canonical_gene, human_symbol, and mouse_symbol columns. "
            "Required when human and mouse symbols do not follow capitalization conventions."
        ),
    )
    parser.add_argument(
        "--missing-gene-policy",
        choices=["error", "skip"],
        default="error",
        help="Fail on genes absent from either dataset, or skip them and report the omission.",
    )
    parser.add_argument("--chunk-nnz", type=int, default=10_000_000)
    parser.add_argument("--min-cells", type=int, default=20)
    parser.add_argument("--min-replicates", type=int, default=2)
    parser.add_argument("--min-common-phases", type=int, default=4)
    parser.add_argument("--min-total-gene-count", type=int, default=20)
    parser.add_argument("--min-detected-cells", type=int, default=20)
    parser.add_argument("--bootstrap", type=int, default=500)
    parser.add_argument("--seed", type=int, default=20260927)
    parser.add_argument(
        "--skip-plots",
        action="store_true",
        help="Write tables without generating PNG/PDF figures.",
    )
    parser.add_argument(
        "--screening-only",
        action="store_true",
        help=(
            "Write gene rankings and trajectory tests without large pseudobulk/stage "
            "tables or per-gene plots. Intended for large gene panels."
        ),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    gene_specs = load_gene_specs(args.genes, args.gene_file, args.ortholog_map)
    specs = [
        DatasetSpec("human", args.human.resolve(), "donor_id"),
        DatasetSpec("mouse", args.mouse.resolve(), "individual_id"),
    ]
    for spec in specs:
        if not spec.path.is_file():
            raise FileNotFoundError(spec.path)
    args.output.mkdir(parents=True, exist_ok=True)

    pseudobulk_tables = []
    qc = []
    missing_genes: list[dict[str, str]] = []
    for spec in specs:
        dataset_pseudobulk, dataset_qc, dataset_missing = read_dataset_pseudobulk(
            spec,
            gene_specs=gene_specs,
            resolutions=["cell_type", "dev_state"],
            chunk_nnz=args.chunk_nnz,
        )
        pseudobulk_tables.append(dataset_pseudobulk)
        qc.append(dataset_qc)
        missing_genes.extend(dataset_missing)

    if missing_genes and args.missing_gene_policy == "error":
        details = "; ".join(
            f"{item['canonical_gene']} ({item['species']}: {item['requested_symbol']})"
            for item in missing_genes
        )
        raise ValueError(
            f"Requested genes missing from an input dataset: {details}. "
            "Use --missing-gene-policy skip to continue with shared genes."
        )
    missing_canonical = {item["canonical_gene"] for item in missing_genes}
    retained_gene_specs = [
        gene_spec
        for gene_spec in gene_specs
        if gene_spec.canonical_gene not in missing_canonical
    ]
    if not retained_gene_specs:
        raise ValueError("None of the requested genes are present in both datasets")
    retained_genes = [gene_spec.canonical_gene for gene_spec in retained_gene_specs]

    pseudobulk = pd.concat(pseudobulk_tables, ignore_index=True)
    pseudobulk = pseudobulk.loc[pseudobulk["gene"].isin(retained_genes)].reset_index(drop=True)
    similarity = compare_trajectories(
        pseudobulk,
        min_cells=args.min_cells,
        min_replicates=args.min_replicates,
        min_common_phases=args.min_common_phases,
        min_total_gene_count=args.min_total_gene_count,
        min_detected_cells=args.min_detected_cells,
        n_bootstrap=args.bootstrap,
        seed=args.seed,
    )
    gene_ranking = rank_genes(similarity)

    if not args.screening_only:
        exact_summary = summarize_pseudobulk(pseudobulk, "stage")
        phase_summary = phase_summary_for_plot(pseudobulk, min_cells=args.min_cells)
        pseudobulk.to_csv(args.output / "donor_pseudobulk.csv", index=False)
        exact_summary.to_csv(args.output / "exact_stage_summary.csv", index=False)
        phase_summary.to_csv(args.output / "aligned_phase_summary.csv", index=False)
    similarity.to_csv(args.output / "trajectory_similarity.csv", index=False)
    similarity.loc[
        similarity["difference_significance"] == "significant"
    ].to_csv(args.output / "significant_trajectory_differences.csv", index=False)
    similarity.loc[
        similarity["difference_significance"] == "suggestive"
    ].to_csv(args.output / "suggestive_trajectory_differences.csv", index=False)
    gene_ranking.to_csv(args.output / "gene_difference_ranking.csv", index=False)
    pd.DataFrame(
        [
            {
                "canonical_gene": gene_spec.canonical_gene,
                "human_symbol": gene_spec.human_symbol,
                "mouse_symbol": gene_spec.mouse_symbol,
                "status": (
                    "skipped_missing"
                    if gene_spec.canonical_gene in missing_canonical
                    else "analyzed"
                ),
            }
            for gene_spec in gene_specs
        ]
    ).to_csv(args.output / "gene_mapping.csv", index=False)
    pd.DataFrame(
        missing_genes,
        columns=["canonical_gene", "species", "requested_symbol", "reason"],
    ).to_csv(args.output / "missing_genes.csv", index=False)
    with (args.output / "dataset_qc.json").open("w", encoding="utf-8") as stream:
        json.dump(qc, stream, ensure_ascii=False, indent=2)
    write_methods(args.output, specs, retained_gene_specs, args)

    if not args.skip_plots and not args.screening_only:
        plot_similarity_heatmaps(similarity, args.output)
        plot_difference_heatmaps(similarity, args.output)
        plot_gene_ranking(gene_ranking, args.output)
        plot_exact_stage_heatmaps(exact_summary, args.output, min_cells=args.min_cells)
        plot_trajectory_pages(phase_summary, similarity, args.output)

    print(f"Analysis complete: {args.output}")
    print(f"Genes analyzed: {', '.join(retained_genes)}")
    print(f"Pseudobulk rows: {len(pseudobulk):,}")
    print(f"Trajectory comparisons: {len(similarity):,}")
    if not similarity.empty:
        print(similarity["similarity_class"].value_counts().to_string())
        print(
            "Globally significant species-by-phase interactions: "
            f"{int(np.sum(similarity['difference_significance'] == 'significant'))}"
        )


if __name__ == "__main__":
    main()
