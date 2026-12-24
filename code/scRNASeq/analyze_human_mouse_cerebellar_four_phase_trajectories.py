#!/usr/bin/env python
"""Recalculate cerebellar NDD trajectories with the cortical four-phase framework."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import developmental_trajectory_core as core
from analyze_human_mouse_cortical_trajectories import (
    PHASE_ORDER,
    descriptive_gene_ranking,
    plot_descriptive_gene_ranking,
)


SCRIPT_DIR = Path(__file__).resolve().parent
WORKSPACE_DIR = SCRIPT_DIR.parents[3]


def add_integration_columns(frame: pd.DataFrame) -> pd.DataFrame:
    result = frame.copy()
    result.insert(0, "brain_region", "cerebellum")
    result["analysis_scope"] = "region_specific"
    result["phase_set"] = "shared_prenatal_neonatal"
    result["integration_schema_version"] = "1.0"
    return result


def make_descriptive(similarity: pd.DataFrame) -> pd.DataFrame:
    result = similarity.copy()
    if result.empty:
        return result
    inferential_columns = (
        "spearman_p",
        "spearman_fdr",
        "spearman_bootstrap_ci_low",
        "spearman_bootstrap_ci_high",
        "pearson_p",
        "pearson_fdr",
        "interaction_f",
        "interaction_df1",
        "interaction_df2",
        "interaction_p",
        "interaction_partial_r2",
        "interaction_fdr_gene",
        "interaction_fdr_global",
    )
    for column in inferential_columns:
        if column in result:
            result[column] = np.nan
    result["descriptive_divergence_score"] = (
        (1 - result["spearman_rho"].clip(-1, 1)) / 2
        + result["z_rmse"]
        + (1 - result["direction_agreement"])
        + result["peak_phase_distance"] / max(len(PHASE_ORDER) - 1, 1)
    )
    result["difference_priority_score"] = result["descriptive_divergence_score"]
    result["difference_significance"] = "not_tested_descriptive_framework"
    result["inference_status"] = "descriptive_matched_four_phase"
    result["human_replicate_type"] = "individual_donor"
    result["mouse_replicate_type"] = "individual_mouse"
    return result


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--human",
        type=Path,
        default=SCRIPT_DIR
        / "snRNA-seq data for human cerebella from 9-12 developmental stages.h5ad",
    )
    parser.add_argument(
        "--mouse",
        type=Path,
        default=SCRIPT_DIR
        / "snRNA-seq data for mouse cerebella from 9-12 developmental stages.h5ad",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=SCRIPT_DIR / "NDD_cerebellum_four_phase_descriptive",
    )
    parser.add_argument(
        "--gene-file",
        type=Path,
        default=WORKSPACE_DIR / "scRNASeq" / "ndd_genes.txt",
        help="NDD gene list; defaults to the sibling workspace's scRNASeq/ndd_genes.txt.",
    )
    parser.add_argument("--genes", nargs="+")
    parser.add_argument("--ortholog-map", type=Path)
    parser.add_argument("--missing-gene-policy", choices=["error", "skip"], default="skip")
    parser.add_argument("--chunk-nnz", type=int, default=10_000_000)
    parser.add_argument("--min-cells", type=int, default=20)
    parser.add_argument("--min-common-phases", type=int, default=4)
    parser.add_argument("--min-total-gene-count", type=int, default=20)
    parser.add_argument("--min-detected-cells", type=int, default=20)
    parser.add_argument("--bootstrap", type=int, default=0)
    parser.add_argument("--seed", type=int, default=20261024)
    parser.add_argument("--skip-plots", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    human = args.human.resolve()
    mouse = args.mouse.resolve()
    for path in (human, mouse):
        if not path.is_file():
            raise FileNotFoundError(path)

    core.PHASE_ORDER = PHASE_ORDER
    gene_specs = core.load_gene_specs(args.genes, args.gene_file, args.ortholog_map)
    specs = [
        core.DatasetSpec("human", human, "donor_id"),
        core.DatasetSpec("mouse", mouse, "individual_id"),
    ]

    tables = []
    qc = []
    missing_genes: list[dict[str, str]] = []
    for spec in specs:
        table, dataset_qc, missing = core.read_dataset_pseudobulk(
            spec,
            gene_specs=gene_specs,
            resolutions=["cell_type"],
            chunk_nnz=args.chunk_nnz,
        )
        tables.append(table)
        qc.append(dataset_qc)
        missing_genes.extend(missing)

    if missing_genes and args.missing_gene_policy == "error":
        details = "; ".join(
            f"{item['canonical_gene']} ({item['species']}: {item['requested_symbol']})"
            for item in missing_genes
        )
        raise ValueError(
            f"Requested genes missing from an input dataset: {details}. "
            "Use --missing-gene-policy skip to continue."
        )
    missing_canonical = {item["canonical_gene"] for item in missing_genes}
    retained = [
        gene_spec.canonical_gene
        for gene_spec in gene_specs
        if gene_spec.canonical_gene not in missing_canonical
    ]
    if not retained:
        raise ValueError("None of the requested genes are present in both datasets")

    pseudobulk = pd.concat(tables, ignore_index=True)
    pseudobulk = pseudobulk.loc[
        pseudobulk["gene"].isin(retained) & pseudobulk["phase"].isin(PHASE_ORDER)
    ].reset_index(drop=True)
    similarity = core.compare_trajectories(
        pseudobulk,
        min_cells=args.min_cells,
        min_replicates=1,
        min_common_phases=args.min_common_phases,
        min_total_gene_count=args.min_total_gene_count,
        min_detected_cells=args.min_detected_cells,
        n_bootstrap=args.bootstrap,
        seed=args.seed,
    )
    similarity = make_descriptive(similarity)
    ranking = descriptive_gene_ranking(similarity)
    if not ranking.empty:
        ranking["inference_status"] = "descriptive_matched_four_phase"
    exact = core.summarize_pseudobulk(pseudobulk, "stage")
    phase = core.phase_summary_for_plot(pseudobulk, min_cells=args.min_cells)
    coverage = (
        pseudobulk.loc[pseudobulk["n_cells"] >= args.min_cells]
        .groupby(["species", "phase", "resolution", "cell_label"], observed=True)
        .agg(n_replicates=("replicate", "nunique"), n_cells=("n_cells", "sum"))
        .reset_index()
    )

    output = args.output.resolve()
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(
            f"Refusing to overwrite non-empty output directory: {output}. "
            "Choose a new --output path."
        )
    output.mkdir(parents=True, exist_ok=True)
    add_integration_columns(pseudobulk).to_csv(
        output / "donor_individual_pseudobulk.csv", index=False
    )
    add_integration_columns(exact).to_csv(output / "exact_stage_summary.csv", index=False)
    add_integration_columns(phase).to_csv(output / "aligned_phase_summary.csv", index=False)
    add_integration_columns(similarity).to_csv(
        output / "trajectory_similarity.csv", index=False
    )
    add_integration_columns(similarity).to_csv(
        output / "region_integration_trajectory_metrics.csv", index=False
    )
    add_integration_columns(ranking).to_csv(
        output / "gene_difference_ranking.csv", index=False
    )
    add_integration_columns(coverage).to_csv(
        output / "replicate_coverage.csv", index=False
    )
    pd.DataFrame(
        missing_genes,
        columns=["canonical_gene", "species", "requested_symbol", "reason"],
    ).to_csv(output / "missing_genes.csv", index=False)
    (output / "input_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")

    methods = [
        "# Human-mouse cerebellar four-phase descriptive trajectory analysis",
        "",
        "## Purpose",
        "",
        "This is a new, non-overwriting recalculation of the existing Cerebellum",
        "analysis using the same four-phase descriptive framework as the Cerebrum",
        "analysis.",
        "",
        "## Shared phases",
        "",
        "- early_prenatal",
        "- mid_prenatal",
        "- late_prenatal",
        "- neonatal",
        "",
        "Juvenile and adult observations remain available in the original analysis",
        "but are intentionally excluded here.",
        "",
        "## Metrics",
        "",
        "Spearman rho, z-RMSE, adjacent-phase direction agreement, peak-phase",
        "distance, and the identical Cerebrum descriptive divergence formula are",
        "reported. Inferential p-values, FDR values, interaction statistics, and",
        "bootstrap confidence intervals are intentionally blank so the two brain",
        "regions can be compared under one descriptive contract.",
        "",
        "## Replicates",
        "",
        "Human pseudobulks use donors; mouse pseudobulks use individual mice.",
        "",
        "## Integration",
        "",
        "region_integration_trajectory_metrics.csv uses integration schema 1.0 and",
        "is intended for result-level Cerebrum-Cerebellum integration.",
    ]
    (output / "METHODS.md").write_text("\n".join(methods) + "\n", encoding="utf-8")

    if not args.skip_plots:
        core.plot_similarity_heatmaps(similarity, output)
        plot_descriptive_gene_ranking(ranking, output)


if __name__ == "__main__":
    main()
