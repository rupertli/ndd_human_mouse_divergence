#!/usr/bin/env python
"""Compare human and mouse cortical developmental gene trajectories."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import developmental_trajectory_core as core


SCRIPT_DIR = Path(__file__).resolve().parent
PHASE_ORDER = ["early_prenatal", "mid_prenatal", "late_prenatal", "neonatal"]
SHARED_CELL_CLASSES = {
    "excitatory_lineage",
    "inhibitory_lineage",
    "astroglial_lineage",
    "oligodendrocyte_lineage",
    "microglia",
    "vascular",
}


def stage_phase_map(path: Path) -> tuple[dict[str, str], list[str]]:
    with h5py.File(path, "r") as handle:
        stage = core.read_h5ad_column(handle["obs"], "author_stage").astype(str)
        phase = core.read_h5ad_column(handle["obs"], "development_phase").astype(str)
    frame = pd.DataFrame({"stage": stage, "phase": phase})
    conflicts = frame.groupby("stage", observed=True)["phase"].nunique()
    if (conflicts > 1).any():
        raise ValueError(f"A stage maps to multiple phases in {path}")
    mapping = frame.drop_duplicates().set_index("stage")["phase"].to_dict()
    ordered_stages = frame.drop_duplicates("stage")["stage"].tolist()
    return mapping, ordered_stages


def configure_core(human: Path, mouse: Path) -> None:
    human_map, human_stages = stage_phase_map(human)
    mouse_map, mouse_stages = stage_phase_map(mouse)
    core.PHASE_ORDER = PHASE_ORDER
    core.PHASE_MAP = {"human": human_map, "mouse": mouse_map}
    core.STAGE_ORDER = {"human": human_stages, "mouse": mouse_stages}
    core.RESIDENT_CELL_TYPES = SHARED_CELL_CLASSES
    core.EXCLUDED_DEV_STATE_PREFIXES = ("excluded",)


def load_manifest_inputs(
    path: Path, phase_schema: str,
) -> tuple[list[core.DatasetSpec], list[str], str]:
    manifest = json.loads(path.read_text(encoding="utf-8"))
    phase_column = (
        "development_phase" if phase_schema == "event"
        else "legacy_development_phase"
    )
    order = manifest["phase_order" if phase_schema == "event" else "legacy_phase_order"]
    specs = [
        core.DatasetSpec(item["species"], (path.parent / item["path"]).resolve(), item["replicate_column"])
        for item in manifest["datasets"]
    ]
    if len({spec.path for spec in specs}) != len(specs):
        raise ValueError("Manifest contains duplicate adapter paths")
    identifiers = [item["dataset_id"] for item in manifest["datasets"]]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("Manifest contains duplicate dataset identifiers")
    if {spec.species for spec in specs} != {"human", "mouse"}:
        raise ValueError("Manifest must contain both human and mouse datasets")
    if not order or len(set(order)) != len(order):
        raise ValueError("Manifest phase order must be nonempty and unique")
    core.PHASE_ORDER = order
    core.RESIDENT_CELL_TYPES = SHARED_CELL_CLASSES
    core.EXCLUDED_DEV_STATE_PREFIXES = ("excluded",)
    return specs, order, phase_column


def configure_manifest_dataset(spec: core.DatasetSpec, phase_column: str) -> pd.DataFrame:
    with h5py.File(spec.path, "r") as handle:
        obs = pd.DataFrame({
            name: core.read_h5ad_column(handle["obs"], name)
            for name in (
                "author_stage", phase_column, "replicate_id", "donor_id",
                "dataset_id", "study", "region", "replicate_type", "analysis_include",
            )
        })
    conflicts = obs.groupby("author_stage", observed=True)[phase_column].nunique()
    if (conflicts > 1).any():
        raise ValueError(f"Conflicting stage-to-phase mapping in {spec.path}")
    core.PHASE_MAP = {
        spec.species: obs.drop_duplicates("author_stage").set_index("author_stage")[phase_column].to_dict()
    }
    # The core sums counts within donor/stage/class; preserve all contributing regions/studies.
    included = obs.loc[obs["analysis_include"].astype(bool)]
    return (
        included.groupby(["replicate_id", "donor_id", "author_stage"], observed=True)
        .agg(**{
            name: (name, lambda values: "|".join(sorted(set(values.astype(str)))))
            for name in ("dataset_id", "study", "region", "replicate_type")
        })
        .reset_index()
        .rename(columns={"replicate_id": "replicate", "author_stage": "stage"})
    )


def add_integration_columns(frame: pd.DataFrame) -> pd.DataFrame:
    result = frame.copy()
    result.insert(0, "brain_region", "cerebrum")
    result["analysis_scope"] = "region_specific"
    result["phase_set"] = "shared_prenatal_neonatal"
    result["integration_schema_version"] = "1.0"
    return result


def descriptive_gene_ranking(similarity: pd.DataFrame) -> pd.DataFrame:
    if similarity.empty:
        return pd.DataFrame()
    ranked = (
        similarity.groupby(["resolution", "gene"], observed=True)
        .agg(
            n_tested_cell_labels=("cell_label", "size"),
            median_spearman_rho=("spearman_rho", "median"),
            median_z_rmse=("z_rmse", "median"),
            median_direction_agreement=("direction_agreement", "median"),
            max_peak_phase_distance=("peak_phase_distance", "max"),
            max_descriptive_divergence_score=("descriptive_divergence_score", "max"),
            mean_descriptive_divergence_score=("descriptive_divergence_score", "mean"),
        )
        .reset_index()
    )
    ranked["inference_status"] = "descriptive_only_pooled_mouse"
    return ranked.sort_values(
        ["resolution", "max_descriptive_divergence_score"],
        ascending=[True, False],
    ).reset_index(drop=True)


def plot_descriptive_gene_ranking(
    ranking: pd.DataFrame,
    output: Path,
    max_genes: int = 50,
) -> None:
    if ranking.empty:
        return
    for resolution, group in ranking.groupby("resolution", observed=True):
        group = group.nlargest(
            max_genes,
            "max_descriptive_divergence_score",
        ).sort_values("max_descriptive_divergence_score")
        fig, ax = plt.subplots(figsize=(8, max(4.5, 0.45 * len(group) + 1.5)))
        ax.barh(group["gene"], group["max_descriptive_divergence_score"], color="#536F9D")
        ax.set_title(
            f"Top {len(group)} descriptive cross-species divergence genes ({resolution})"
        )
        ax.set_xlabel("Maximum descriptive divergence score")
        ax.set_ylabel("Gene")
        ax.grid(axis="x", alpha=0.2)
        fig.tight_layout()
        fig.savefig(output / f"gene_descriptive_divergence_{resolution}.png", dpi=180)
        plt.close(fig)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--human",
        type=Path,
        default=SCRIPT_DIR / "cortical_processed" / "human_prenatal_postnatal_cortex.h5ad",
    )
    parser.add_argument(
        "--mouse",
        type=Path,
        default=SCRIPT_DIR / "cortical_processed" / "mouse_prenatal_postnatal_neocortex.h5ad",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=SCRIPT_DIR / "human_mouse_cortical_trajectory",
    )
    parser.add_argument("--genes", nargs="+")
    parser.add_argument("--gene-file", type=Path)
    parser.add_argument("--ortholog-map", type=Path)
    parser.add_argument("--missing-gene-policy", choices=["error", "skip"], default="error")
    parser.add_argument("--chunk-nnz", type=int, default=10_000_000)
    parser.add_argument("--min-cells", type=int, default=20)
    parser.add_argument("--min-common-phases", type=int, default=4)
    parser.add_argument("--min-total-gene-count", type=int, default=20)
    parser.add_argument("--min-detected-cells", type=int, default=20)
    parser.add_argument("--bootstrap", type=int, default=500)
    parser.add_argument("--seed", type=int, default=20261019)
    parser.add_argument("--skip-plots", action="store_true")
    parser.add_argument("--dataset-manifest", type=Path)
    parser.add_argument("--phase-schema", choices=("event", "legacy"), default="event")
    parser.add_argument(
        "--pseudobulk-cache-directory", type=Path,
        help="Write/reuse local per-dataset pseudobulks, validated against adapter and gene settings.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    human = args.human.resolve()
    mouse = args.mouse.resolve()
    if args.dataset_manifest:
        specs, phase_order, phase_column = load_manifest_inputs(
            args.dataset_manifest.resolve(), args.phase_schema,
        )
    else:
        for path in (human, mouse):
            if not path.is_file():
                raise FileNotFoundError(path)
        configure_core(human, mouse)
        specs = [
            core.DatasetSpec("human", human, "replicate_id"),
            core.DatasetSpec("mouse", mouse, "replicate_id"),
        ]
        phase_order = PHASE_ORDER
        phase_column = "development_phase"
    gene_specs = core.load_gene_specs(args.genes, args.gene_file, args.ortholog_map)

    tables = []
    qc = []
    missing_genes: list[dict[str, str]] = []
    for spec in specs:
        provenance = configure_manifest_dataset(spec, phase_column) if args.dataset_manifest else None
        cache_path = None
        cache_key = {
            "adapter": str(spec.path), "size": spec.path.stat().st_size,
            "mtime_ns": spec.path.stat().st_mtime_ns,
            "species": spec.species, "replicate_column": spec.replicate_column,
            "genes": [(gene.canonical_gene, gene.human_symbol, gene.mouse_symbol) for gene in gene_specs],
            "format": 1,
        }
        if args.pseudobulk_cache_directory and args.dataset_manifest:
            args.pseudobulk_cache_directory.mkdir(parents=True, exist_ok=True)
            cache_path = args.pseudobulk_cache_directory / f"{spec.path.stem}.pkl"
        if cache_path and cache_path.is_file():
            cached = pd.read_pickle(cache_path)
            if cached["key"] != cache_key:
                raise ValueError(f"Stale pseudobulk cache: {cache_path}; remove this specific file before rerunning")
            table, dataset_qc, missing = cached["table"], cached["qc"], cached["missing"]
            table["phase"] = table["stage"].map(core.PHASE_MAP[spec.species])
        else:
            print(f"Aggregating {spec.species}: {spec.path.name}", flush=True)
            table, dataset_qc, missing = core.read_dataset_pseudobulk(
                spec,
                gene_specs=gene_specs,
                resolutions=["cell_type"],
                chunk_nnz=args.chunk_nnz,
            )
            if cache_path:
                pd.to_pickle({"key": cache_key, "table": table, "qc": dataset_qc, "missing": missing}, cache_path)
        if provenance is not None:
            table = table.merge(provenance, on=["replicate", "donor_id", "stage"], validate="many_to_one")
            dataset_id = str(provenance["dataset_id"].iloc[0])
            missing = [dict(item, dataset_id=dataset_id) for item in missing]
            dataset_qc["dataset_id"] = dataset_id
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
        spec.canonical_gene for spec in gene_specs if spec.canonical_gene not in missing_canonical
    ]
    if not retained:
        raise ValueError("None of the requested genes are present in both datasets")

    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    pseudobulk = pd.concat(tables, ignore_index=True)
    pseudobulk = pseudobulk.loc[pseudobulk["gene"].isin(retained)].reset_index(drop=True)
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
    if not similarity.empty:
        if args.dataset_manifest:
            phase_positions = {phase: index for index, phase in enumerate(phase_order)}
            similarity["peak_phase_distance"] = (
                similarity["human_peak_phase"].map(phase_positions)
                - similarity["mouse_peak_phase"].map(phase_positions)
            ).abs()
        for column in (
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
        ):
            if column in similarity:
                similarity[column] = np.nan
        similarity["descriptive_divergence_score"] = (
            (1 - similarity["spearman_rho"].clip(-1, 1)) / 2
            + similarity["z_rmse"]
            + (1 - similarity["direction_agreement"])
            + similarity["peak_phase_distance"] / max(len(phase_order) - 1, 1)
        )
        similarity["difference_priority_score"] = similarity[
            "descriptive_divergence_score"
        ]
        if "difference_significance" in similarity:
            similarity["difference_significance"] = "not_tested_pooled_mouse"
        similarity["inference_status"] = "descriptive_only_pooled_mouse"
        similarity["human_replicate_type"] = "individual_donor"
        similarity["mouse_replicate_type"] = "pooled_library"
        if args.dataset_manifest:
            similarity["inference_status"] = "descriptive_mixed_study_region_and_replication"
            similarity["human_replicate_type"] = "individual_donor"
            similarity["mouse_replicate_type"] = "individual_donor_and_pooled_library"
            similarity["difference_significance"] = "not_tested_mixed_study_region_and_replication"
            similarity["alignment_status"] = (
                "exploratory_baseline_event_model" if args.phase_schema == "event"
                else "legacy_coarse_phase_sensitivity"
            )

    exact = core.summarize_pseudobulk(pseudobulk, "stage")
    phase = core.phase_summary_for_plot(pseudobulk, min_cells=args.min_cells)
    ranking = descriptive_gene_ranking(similarity)
    if args.dataset_manifest and not ranking.empty:
        ranking["inference_status"] = "descriptive_mixed_study_region_and_replication"
    coverage_keys = ["species", "phase", "resolution", "cell_label"]
    if args.dataset_manifest:
        coverage_keys.append("dataset_id")
    coverage = (
        pseudobulk.loc[pseudobulk["n_cells"] >= args.min_cells]
        .drop_duplicates(coverage_keys + ["replicate", "donor_id", "stage"])
        .groupby(coverage_keys, observed=True)
        .agg(
            n_replicates=("replicate", "nunique"),
            n_cells=("n_cells", "sum"),
        )
        .reset_index()
    )

    def integrated(frame: pd.DataFrame) -> pd.DataFrame:
        result = add_integration_columns(frame)
        if args.dataset_manifest:
            result["analysis_scope"] = "mixed_cortical_regions_descriptive"
            result["phase_set"] = "exploratory_event_five_bins" if args.phase_schema == "event" else "shared_prenatal_neonatal"
            result["integration_schema_version"] = "2.0"
        return result

    integrated(pseudobulk).to_csv(output / "donor_pool_pseudobulk.csv", index=False)
    integrated(exact).to_csv(output / "exact_stage_summary.csv", index=False)
    integrated(phase).to_csv(output / "aligned_phase_summary.csv", index=False)
    integrated(similarity).to_csv(output / "trajectory_similarity.csv", index=False)
    integrated(ranking).to_csv(output / "gene_difference_ranking.csv", index=False)
    integrated(coverage).to_csv(output / "replicate_coverage.csv", index=False)
    integrated(similarity).to_csv(
        output / "region_integration_trajectory_metrics.csv",
        index=False,
    )
    pd.DataFrame(
        missing_genes,
        columns=["canonical_gene", "species", "requested_symbol", "reason"] + (["dataset_id"] if args.dataset_manifest else []),
    ).to_csv(output / "missing_genes.csv", index=False)
    (output / "input_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")

    methods = [
        "# Human-mouse cortical developmental trajectory analysis",
        "",
        "## Scope",
        "",
        "Velmeshev et al. human cortex is compared with wild-type Di Bella et al.",
        "mouse neocortex across early, mid, and late prenatal development and the",
        "neonatal period.",
        "",
        "## Replication and inference",
        "",
        "Human pseudobulks use individual donors. Mouse pseudobulks use pooled",
        "libraries; most stages have one pool. Cross-species trajectory metrics are",
        "therefore descriptive. Species-by-phase p-values and FDR values are not",
        "reported, and cells are never treated as biological replicates.",
        "",
        "## Future brain-region integration",
        "",
        "All primary tables include brain_region, analysis_scope, phase_set, and",
        "integration_schema_version. region_integration_trajectory_metrics.csv is",
        "the stable result-level input for a future cerebrum-cerebellum comparison.",
    ]
    if args.dataset_manifest:
        methods = [
            "# Enriched human-mouse cortical developmental trajectories",
            "",
            "Four dataset adapters were combined at donor-level pseudobulk, not cell-level integration.",
            "Inputs: " + ", ".join(spec.path.name for spec in specs),
            "Phase schema: " + args.phase_schema + "; phase order: " + ", ".join(phase_order),
            "Minimum shared phases: " + str(args.min_common_phases),
            "Minimum cells per donor/pool-stage-class pseudobulk: " + str(args.min_cells),
            "",
            "The event schema is an approved exploratory Workman 2013 baseline model.",
            "It does not apply cortical-neurogenesis interaction corrections; bins are analyst choices.",
            "Out-of-range ages are retained in expression tables but excluded from trajectory comparisons.",
            "Original postconception ages are used, not expression-derived synchronized ages.",
            "Original legacy phases are retained for a separate sensitivity run.",
            "",
            "Wang donors matching NIH or exact donor IDs in the existing human atlas are excluded",
            "from the combined input; remaining unidentified overlap cannot be ruled out.",
            "Ambiguous multipotent progenitors in the new studies are excluded.",
            "Counts are summed within dataset/donor/age/class; regions within a donor are pooled",
            "and contributing region/study labels remain in the pseudobulk table.",
            "No batch-corrected values are used. Metrics are descriptive, not disease-effect tests.",
            "Regional mixtures, study effects, neuronal enrichment and cell/nucleus assay differences",
            "can influence trajectories; these outputs are not a region-matched confirmatory analysis.",
            "Di Bella pools are not independent animals. No inferential p-values are reported.",
            "Genes missing in any input are excluded globally under the skip policy.",
            "Mouse symbol matching retains the existing capitalization convention, not verified orthology.",
        ]
    (output / "METHODS.md").write_text("\n".join(methods) + "\n", encoding="utf-8")

    if not args.skip_plots:
        core.plot_similarity_heatmaps(similarity, output)
        plot_descriptive_gene_ranking(ranking, output)


if __name__ == "__main__":
    main()
