#!/usr/bin/env python
"""Create prioritized CSV and Excel summaries for the full NDD trajectory screen."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


LINEAGE_PAIRS = {
    "interneuron": {
        "cell_type": {"interneuron"},
        "dev_state": {"interneuron_defined"},
    },
    "granule_lineage": {
        "cell_type": {"cerebellar granule cell"},
        "dev_state": {"GC_diff_1", "GC_diff_2"},
    },
}


def lineage_replication(significant: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gene, group in significant.groupby("gene", observed=True):
        replicated = []
        for lineage, labels in LINEAGE_PAIRS.items():
            broad = group.loc[
                (group["resolution"] == "cell_type")
                & group["cell_label"].isin(labels["cell_type"])
            ]
            fine = group.loc[
                (group["resolution"] == "dev_state")
                & group["cell_label"].isin(labels["dev_state"])
            ]
            if not broad.empty and not fine.empty:
                replicated.append(lineage)
        rows.append(
            {
                "gene": gene,
                "replicated_lineages": "|".join(replicated),
                "n_replicated_lineages": len(replicated),
            }
        )
    return pd.DataFrame(rows)


def build_summaries(output_dir: Path) -> dict[str, pd.DataFrame]:
    tests = pd.read_csv(output_dir / "trajectory_similarity.csv")
    provenance = pd.read_csv(output_dir / "ndd_gene_provenance.csv")
    mapping = pd.read_csv(output_dir / "gene_mapping.csv")
    missing = pd.read_csv(output_dir / "missing_genes.csv")
    significant = tests.loc[tests["difference_significance"] == "significant"].copy()
    replication = lineage_replication(significant)

    gene_summary = (
        tests.groupby("gene", observed=True)
        .agg(
            n_tests=("cell_label", "size"),
            n_significant=("difference_significance", lambda x: int((x == "significant").sum())),
            n_suggestive=("difference_significance", lambda x: int((x == "suggestive").sum())),
            min_global_fdr=("interaction_fdr_global", "min"),
            max_partial_r2=("interaction_partial_r2", "max"),
            median_partial_r2=("interaction_partial_r2", "median"),
            median_spearman_rho=("spearman_rho", "median"),
        )
        .reset_index()
        .merge(replication, on="gene", how="left")
        .merge(provenance, on="gene", how="left")
    )
    gene_summary["n_replicated_lineages"] = (
        gene_summary["n_replicated_lineages"].fillna(0).astype(int)
    )
    gene_summary["replicated_lineages"] = gene_summary["replicated_lineages"].fillna("")
    gene_summary["priority_class"] = "single_resolution_or_not_significant"
    gene_summary.loc[
        (gene_summary["n_replicated_lineages"] > 0)
        & (gene_summary["source_count"] >= 2),
        "priority_class",
    ] = "high_confidence"
    gene_summary.loc[
        (gene_summary["n_replicated_lineages"] > 0)
        & (gene_summary["source_count"] == 1),
        "priority_class",
    ] = "replicated_single_source"
    gene_summary.loc[
        (gene_summary["n_significant"] > 0)
        & (gene_summary["n_replicated_lineages"] == 0)
        & (gene_summary["source_count"] >= 2),
        "priority_class",
    ] = "multi_source_single_resolution"
    rank_map = {
        "high_confidence": 0,
        "replicated_single_source": 1,
        "multi_source_single_resolution": 2,
        "single_resolution_or_not_significant": 3,
    }
    gene_summary["_rank"] = gene_summary["priority_class"].map(rank_map)
    gene_summary = gene_summary.sort_values(
        ["_rank", "n_replicated_lineages", "n_significant", "min_global_fdr", "max_partial_r2"],
        ascending=[True, False, False, True, False],
    ).drop(columns="_rank")

    significant = significant.merge(
        gene_summary[
            [
                "gene",
                "priority_class",
                "replicated_lineages",
                "source_count",
                "sources",
                "sysndd_categories",
                "sfari_gene_score",
                "dbd_phenotypes",
            ]
        ],
        on="gene",
        how="left",
        validate="many_to_one",
    )
    high_confidence = gene_summary.loc[
        gene_summary["priority_class"] == "high_confidence"
    ].copy()
    overview = pd.DataFrame(
        [
            ["Input union genes", len(provenance)],
            ["Mapped in both species", int((mapping["status"] == "analyzed").sum())],
            ["Genes with testable trajectories", tests["gene"].nunique()],
            ["Trajectory tests", len(tests)],
            ["Significant trajectory tests (global FDR < 0.05)", len(significant)],
            ["Genes with >=1 significant trajectory", significant["gene"].nunique()],
            ["Genes replicated across broad/fine lineage labels", int((gene_summary["n_replicated_lineages"] > 0).sum())],
            ["High-confidence genes (replicated + >=2 sources)", len(high_confidence)],
        ],
        columns=["metric", "value"],
    )
    tables = {
        "Overview": overview,
        "High confidence": high_confidence,
        "Gene summary": gene_summary,
        "Significant tests": significant,
        "Missing genes": missing,
        "Gene provenance": provenance,
    }
    validation_file = (
        output_dir.parent
        / "NDD_top10_bootstrap_validation"
        / "trajectory_similarity.csv"
    )
    if validation_file.exists():
        validation = pd.read_csv(validation_file)[
            [
                "resolution",
                "cell_label",
                "gene",
                "spearman_rho",
                "spearman_bootstrap_ci_low",
                "spearman_bootstrap_ci_high",
                "similarity_class",
            ]
        ].rename(
            columns={
                "spearman_rho": "bootstrap_run_spearman_rho",
                "similarity_class": "bootstrap_run_similarity_class",
            }
        )
        full_statistics = tests[
            [
                "resolution",
                "cell_label",
                "gene",
                "interaction_fdr_global",
                "interaction_partial_r2",
                "difference_significance",
                "human_peak_phase",
                "mouse_peak_phase",
            ]
        ]
        tables["Top10 bootstrap"] = validation.merge(
            full_statistics,
            on=["resolution", "cell_label", "gene"],
            how="left",
            validate="one_to_one",
        ).sort_values(
            ["gene", "resolution", "cell_label"],
        )
    return tables


def write_workbook(tables: dict[str, pd.DataFrame], path: Path) -> None:
    workbook = Workbook()
    workbook.remove(workbook.active)
    header_fill = PatternFill("solid", fgColor="1F4E78")
    for sheet_name, table in tables.items():
        sheet = workbook.create_sheet(sheet_name[:31])
        sheet.append(list(table.columns))
        for row in table.itertuples(index=False, name=None):
            sheet.append([None if pd.isna(value) else value for value in row])
        for cell in sheet[1]:
            cell.font = Font(name="Arial", bold=True, color="FFFFFF")
            cell.fill = header_fill
            cell.alignment = Alignment(vertical="top", wrap_text=True)
        for row in sheet.iter_rows(min_row=2):
            for cell in row:
                cell.font = Font(name="Arial")
                cell.alignment = Alignment(vertical="top", wrap_text=True)
        for index, column in enumerate(table.columns, 1):
            values = [str(column)] + [str(value) for value in table[column].head(200)]
            sheet.column_dimensions[get_column_letter(index)].width = min(
                max(len(value) for value in values) + 2,
                45,
            )
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions
    workbook.save(path)


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=script_dir / "NDD_human_mouse_trajectory",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    tables = build_summaries(args.output_dir)
    tables["High confidence"].to_csv(
        args.output_dir / "high_confidence_genes.csv",
        index=False,
    )
    tables["Gene summary"].to_csv(
        args.output_dir / "prioritized_gene_summary.csv",
        index=False,
    )
    tables["Significant tests"].to_csv(
        args.output_dir / "significant_tests_with_evidence.csv",
        index=False,
    )
    if "Top10 bootstrap" in tables:
        tables["Top10 bootstrap"].to_csv(
            args.output_dir / "top10_bootstrap_validation.csv",
            index=False,
        )
    write_workbook(tables, args.output_dir / "NDD_human_mouse_trajectory_summary.xlsx")
    print(tables["Overview"].to_string(index=False))


if __name__ == "__main__":
    main()
