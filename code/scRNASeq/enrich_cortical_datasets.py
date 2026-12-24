#!/usr/bin/env python
"""Prepare four study-aware cortical count adapters without copying count matrices."""

from __future__ import annotations

import argparse
import json
import os
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from prepare_cortical_datasets import (
    SCRIPT_DIR,
    human_phase,
    initialize_h5ad,
    read_h5ad_column,
    sha256,
    slug,
    write_dataframe,
)


PHASE_ORDER = [f"event_bin_{index}" for index in range(1, 6)]
EVENT_EDGES = np.asarray([0.20, 0.35, 0.50, 0.65, 0.80, 1.00])
LEGACY_ORDER = ["early_prenatal", "mid_prenatal", "late_prenatal", "neonatal"]
MODEL = {
    "citation": "https://pmc.ncbi.nlm.nih.gov/articles/PMC3928428/table/T2/",
    "formula": "event_score = (ln(postconception_days) - constant) / slope",
    "human": {"constant": 3.167, "slope": 3.720},
    "mouse": {"constant": 2.145, "slope": 1.894},
    "mouse_birth_pc_days": 18.5,
    "event_edges": EVENT_EDGES.tolist(),
    "status": "exploratory_baseline_model_not_cortical_neurogenesis_corrected",
}
WANG_CLASSES = {
    "Glutamatergic neuron": "excitatory_lineage",
    "IPC-EN": "excitatory_lineage",
    "Cajal-Retzius cell": "excitatory_lineage",
    "GABAergic neuron": "inhibitory_lineage",
    "Astrocyte": "astroglial_lineage",
    "OPC": "oligodendrocyte_lineage",
    "Oligodendrocyte": "oligodendrocyte_lineage",
    "Microglia": "microglia",
    "Vascular": "vascular",
}
WANG_EXCLUSIONS = {
    "Radial glia": "ambiguous_multipotent_progenitor",
    "IPC-Glia": "ambiguous_multipotent_progenitor",
    "Unknown": "unknown_annotation",
}
GAO_CLASSES = {
    **{label: "excitatory_lineage" for label in (
        "CR Glut", "IMN CR", "IMN IT", "IMN nonIT", "IP IT", "IP nonIT",
        "L2/3 IT CTX Glut", "L4/5 IT CTX Glut", "L5 ET CTX Glut",
        "L5 IT CTX Glut", "L5 NP CTX Glut", "L6 CT CTX Glut",
        "L6 IT CTX Glut", "L6b CTX Glut",
    )},
    **{label: "inhibitory_lineage" for label in (
        "CGE GABA", "Lamp5 Gaba", "Lamp5 Lhx6 Gaba", "MGE GABA",
        "MGE GABA RG", "Pvalb Gaba", "Pvalb chandelier Gaba",
        "Sncg Gaba", "Sst Chodl Gaba", "Sst Gaba", "Vip Gaba",
    )},
    "Astro-TE NN": "astroglial_lineage",
    "OPC NN": "oligodendrocyte_lineage",
    "Oligo NN": "oligodendrocyte_lineage",
    "Microglia NN": "microglia",
    **{label: "vascular" for label in ("ABC NN", "Endo NN", "Peri NN", "SMC NN", "VLMC NN")},
}
GAO_EXCLUSIONS = {
    "NEC": "ambiguous_multipotent_progenitor",
    "RG": "ambiguous_multipotent_progenitor",
    "Glioblast": "ambiguous_multipotent_progenitor",
    "BAM NN": "non_microglial_immune",
    "CLA-EPd-CTX Car3 Glut": "non_isocortical_population",
    "L6b/CT ENT Glut": "non_isocortical_population",
}


def event_alignment(species: str, days: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    days = np.asarray(days, dtype=float)
    if not np.all(np.isfinite(days) & (days > 0)):
        raise ValueError("Postconception ages must be finite and positive")
    coefficients = MODEL[species]
    scores = (np.log(days) - coefficients["constant"]) / coefficients["slope"]
    for edge in EVENT_EDGES:
        scores[np.isclose(scores, edge, rtol=0, atol=1e-12)] = edge
    bins = np.searchsorted(EVENT_EDGES, scores, side="right") - 1
    bins[np.isclose(scores, EVENT_EDGES[-1], rtol=0, atol=1e-12)] = len(PHASE_ORDER) - 1
    phases = np.full(len(days), "outside_alignment_range", dtype=object)
    valid = (scores >= EVENT_EDGES[0]) & (scores <= EVENT_EDGES[-1] + 1e-12)
    phases[valid] = np.asarray(PHASE_ORDER, dtype=object)[bins[valid]]
    return scores, phases


def mouse_pc_days(stage: str) -> float:
    match = re.fullmatch(r"([EP])(\d+(?:\.\d+)?)", stage)
    if match is None:
        raise ValueError(f"Unsupported mouse age: {stage!r}")
    value = float(match[2])
    return value if match[1] == "E" else value + MODEL["mouse_birth_pc_days"]


def mouse_legacy_phase(stage: str) -> str:
    days = mouse_pc_days(stage)
    if stage.startswith("P"):
        return "neonatal" if float(stage[1:]) <= 4 else "mouse_only_postneonatal"
    if days <= 12.5:
        return "early_prenatal"
    return "mid_prenatal" if days <= 15.5 else "late_prenatal"


def canonical_human_donor(value: str) -> str:
    return re.sub(r"^NIH-", "", value.strip(), flags=re.IGNORECASE)


def map_classes(labels: pd.Series, mapping: dict[str, str], exclusions: dict[str, str]) -> tuple[pd.Series, pd.Series]:
    unknown = sorted(set(labels) - set(mapping) - set(exclusions))
    if unknown:
        raise ValueError(f"Unmapped source annotations: {unknown}")
    classes = labels.map(mapping).fillna("excluded")
    reasons = labels.map(exclusions).fillna("")
    return classes, reasons


def read_obs(handle: h5py.File) -> pd.DataFrame:
    return pd.DataFrame({column: read_h5ad_column(handle["obs"], column) for column in handle["obs"]})


def checked_count_sums(matrix: h5py.Group, block_nnz: int = 5_000_000) -> np.ndarray:
    if matrix.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError("Source counts must be CSR encoded")
    shape = tuple(int(value) for value in matrix.attrs["shape"])
    indptr = matrix["indptr"][:]
    if len(indptr) != shape[0] + 1 or indptr[0] != 0 or np.any(np.diff(indptr) < 0):
        raise ValueError("Invalid CSR row pointers")
    data = matrix["data"]
    indices = matrix["indices"]
    if indptr[-1] != len(data) or len(data) != len(indices):
        raise ValueError("CSR data lengths disagree")
    sums = np.zeros(shape[0], dtype=float)
    for start in range(0, len(data), block_nnz):
        end = min(start + block_nnz, len(data))
        values = data[start:end]
        features = indices[start:end]
        if not np.all(np.isfinite(values) & (values >= 0) & (values == np.floor(values))):
            raise ValueError(f"Source matrix contains non-count values at nnz offset {start}")
        if np.any((features < 0) | (features >= shape[1])):
            raise ValueError(f"Invalid feature index at nnz offset {start}")
        rows = np.searchsorted(indptr, np.arange(start, end), side="right") - 1
        sums += np.bincount(rows, weights=values.astype(float), minlength=shape[0])
    return sums


def write_adapter(source: Path, matrix_key: str, output: Path, obs: pd.DataFrame, species: str, dataset: str) -> dict:
    if source.resolve() == output.resolve() or output.exists():
        raise FileExistsError(f"Refusing to overwrite adapter/source: {output}")
    with h5py.File(source, "r") as handle:
        matrix = handle[matrix_key]
        print(f"{dataset}: validating every count and calculating library sizes", flush=True)
        obs["size_factor"] = checked_count_sums(matrix)
        if len(obs) != int(matrix.attrs["shape"][0]) or not obs["_index"].is_unique:
            raise ValueError("Cell metadata does not match source matrix")
        var_key = "raw/var" if matrix_key == "raw/X" else "var"
        var_node = handle[var_key]
        index_key = var_node.attrs["_index"]
        feature_ids = read_h5ad_column(var_node, index_key)
        symbols = read_h5ad_column(var_node, "feature_name") if "feature_name" in var_node else feature_ids
        var = pd.DataFrame({"_index": feature_ids, "feature_name": symbols})
    scores, phases = event_alignment(species, obs["postconception_days"].to_numpy(float))
    obs["event_score"] = scores
    obs["development_phase"] = phases
    obs["dataset_id"] = dataset
    obs["brain_region"] = "cerebrum"
    obs["replicate_id"] = dataset + ":" + obs["donor_id"].astype(str)
    obs["_index"] = dataset + ":" + obs["_index"].astype(str)
    obs["cell_type"] = obs["cell_class"]
    obs["cross_species_state"] = obs["cell_class"]
    obs["dev_state"] = obs["native_dev_state"].map(slug)
    obs["analysis_include"] = obs["cell_class"].ne("excluded") & obs["exclusion_reason"].eq("")
    obs["source_file"] = str(source.resolve())
    with initialize_h5ad(output) as handle:
        relative_source = os.path.relpath(source, output.parent).replace("\\", "/")
        handle["X"] = h5py.ExternalLink(relative_source, "/" + matrix_key)
        write_dataframe(handle.create_group("obs"), obs, "_index")
        write_dataframe(handle.create_group("var"), var, "_index")
    included = obs.loc[obs["analysis_include"]]
    qc = {
        "species": species, "dataset_id": dataset,
        "source_file": str(source.resolve()), "source_sha256": sha256(source),
        "adapter": str(output.resolve()), "count_matrix": matrix_key,
        "cells_total": len(obs), "cells_analysis_include": len(included),
        "features": len(var), "donors": included["donor_id"].nunique(),
        "phase_counts": included["development_phase"].value_counts().to_dict(),
        "class_counts": included["cell_class"].value_counts().to_dict(),
        "exclusions": obs.loc[~obs["analysis_include"], "exclusion_reason"].value_counts().to_dict(),
        "overlapping_donors_excluded": sorted(obs.loc[
            obs["exclusion_reason"].eq("donor_overlap_with_existing_human_atlas"), "donor_id"
        ].unique().tolist()),
        "counts_validation": "all entries finite, nonnegative, integer-valued; all library sizes recomputed",
    }
    output.with_suffix(".qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
    return qc


def coverage(obs: pd.DataFrame, species: str, dataset: str) -> pd.DataFrame:
    data = obs.loc[obs["analysis_include"]]
    keys = ["donor_id", "development_phase", "legacy_development_phase", "cell_class"]
    result = data.groupby(keys, observed=True).size().rename("n_cells").reset_index()
    result.insert(0, "dataset_id", dataset)
    result.insert(0, "species", species)
    result["passes_20_cells"] = result["n_cells"] >= 20
    return result


def prepare(output: Path, source_dir: Path, human_metadata: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    specs = []
    coverage_tables = []
    mapping_rows = []
    human_meta = pd.read_csv(human_metadata, sep="\t", low_memory=False)
    prior = source_dir / "human_prenatal_postnatal_cortex.h5ad"
    with h5py.File(prior, "r") as handle:
        prior_obs = read_obs(handle)
    if not np.array_equal(prior_obs["_index"].to_numpy(), human_meta["Cell_ID"].astype(str).to_numpy()):
        raise ValueError("Original human adapter and age metadata cell order differ")
    existing_donors = set(prior_obs.loc[prior_obs["analysis_include"], "donor_id"].map(canonical_human_donor))

    for dataset, species, filename, matrix_key in (
        ("Velmeshev_2023", "human", "human_prenatal_postnatal_cortex.h5ad", "X"),
        ("Di_Bella_2021", "mouse", "mouse_prenatal_postnatal_neocortex.h5ad", "X"),
        ("Wang_2025", "human", "a4310202-4dc8-4e1b-a96d-d9675f5b14d1.h5ad", "raw/X"),
        ("Gao_2025", "mouse", "DevVIS_scRNA_processed.h5ad", "X"),
    ):
        source = source_dir / filename
        with h5py.File(source, "r") as handle:
            raw = read_obs(handle)
        if dataset in {"Velmeshev_2023", "Di_Bella_2021"}:
            obs = raw.copy()
            obs["legacy_development_phase"] = obs["development_phase"]
            obs["postconception_days"] = (
                human_meta["Age_(days)"].to_numpy(float) if species == "human"
                else obs["author_stage"].map(mouse_pc_days)
            )
            obs["exclusion_reason"] = np.where(obs["analysis_include"], "", "original_adapter_exclusion")
        elif dataset == "Wang_2025":
            classes, reasons = map_classes(raw["Subclass"], WANG_CLASSES, WANG_EXCLUSIONS)
            ages = raw["Estimated_postconceptional_age_in_days"].to_numpy(float)
            legacy = [
                human_phase("", days, {"Second_trimester": "2nd trimester", "Third_trimester": "3rd trimester", "Infancy": "0-1 years"}.get(group, group))
                if group != "First_trimester" else "human_only_first_trimester"
                for days, group in zip(ages, raw["Group"])
            ]
            obs = pd.DataFrame({
                "_index": raw["_index"], "author_stage": ["PC" + str(int(age)) for age in ages],
                "postconception_days": ages, "legacy_development_phase": legacy,
                "donor_id": raw["donor_id"], "sample_id": raw["Sample_ID"],
                "batch": raw["Sample_ID"], "cell_class": classes,
                "native_cell_type": raw["Subclass"], "native_dev_state": raw["Type_updated"],
                "tissue": raw["tissue"], "region": raw["Region"], "sex": raw["sex"],
                "assay": raw["assay"], "replicate_type": "individual_donor",
                "study": dataset, "exclusion_reason": reasons,
            })
            overlap = obs["donor_id"].map(canonical_human_donor).isin(existing_donors)
            obs.loc[overlap & obs["exclusion_reason"].eq(""), "exclusion_reason"] = "donor_overlap_with_existing_human_atlas"
        else:
            classes, reasons = map_classes(raw["subclass_label"], GAO_CLASSES, GAO_EXCLUSIONS)
            obs = pd.DataFrame({
                "_index": raw["_index"], "author_stage": raw["Age"],
                "postconception_days": raw["Age"].map(mouse_pc_days),
                "legacy_development_phase": raw["Age"].map(mouse_legacy_phase),
                "donor_id": raw["donor_name"], "sample_id": raw["library_prep"],
                "batch": raw["batch"], "cell_class": classes,
                "native_cell_type": raw["subclass_label"], "native_dev_state": raw["cluster_label"],
                "tissue": "neocortex", "region": raw["roi"], "sex": raw["sex"],
                "assay": "10x_3prime_scRNA", "replicate_type": "individual_donor",
                "study": dataset, "exclusion_reason": reasons,
                "facs_population_plan": raw["facs_population_plan"],
                "source_synchronized_age": raw["SynchronizedAge"],
            })
        if (obs["donor_id"].astype(str).str.strip() == "").any():
            raise ValueError(f"Missing donor identities in {dataset}")
        if obs.groupby("donor_id", observed=True)["postconception_days"].nunique().max() > 1:
            raise ValueError(f"A donor has conflicting ages in {dataset}")
        adapter = output / f"{dataset.lower()}_adapter.h5ad"
        qc = write_adapter(source, matrix_key, adapter, obs, species, dataset)
        coverage_tables.append(coverage(obs, species, dataset))
        specs.append({"species": species, "dataset_id": dataset, "path": adapter.name, "replicate_column": "replicate_id", "qc": qc})
        if dataset in {"Wang_2025", "Gao_2025"}:
            field = "Subclass" if species == "human" else "subclass_label"
            for label in raw[field].unique():
                subset = obs.loc[raw[field].eq(label)]
                mapping_rows.append({
                    "dataset_id": dataset, "source_label": label,
                    "cell_class": subset["cell_class"].iloc[0],
                    "exclusion_reason": (WANG_EXCLUSIONS if species == "human" else GAO_EXCLUSIONS).get(label, ""),
                })
        print(f"{dataset}: {qc['cells_analysis_include']:,}/{qc['cells_total']:,} included", flush=True)

    manifest = {
        "phase_order": PHASE_ORDER, "legacy_phase_order": LEGACY_ORDER,
        "alignment_model": MODEL, "datasets": specs,
    }
    (output / "dataset_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    pd.concat(coverage_tables, ignore_index=True).to_csv(output / "donor_class_phase_coverage.csv", index=False)
    pd.DataFrame(mapping_rows).to_csv(output / "new_cell_type_mapping.csv", index=False)
    boundaries = pd.DataFrame({"event_score": EVENT_EDGES})
    for species in ("human", "mouse"):
        boundaries[f"{species}_pc_days"] = np.exp(MODEL[species]["constant"] + MODEL[species]["slope"] * EVENT_EDGES)
    boundaries["mouse_postnatal_days"] = boundaries["mouse_pc_days"] - MODEL["mouse_birth_pc_days"]
    boundaries.to_csv(output / "alignment_boundaries.csv", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-directory", type=Path, default=SCRIPT_DIR / "cortical_processed")
    parser.add_argument("--output-directory", type=Path, default=SCRIPT_DIR / "cortical_enriched")
    parser.add_argument("--human-metadata", type=Path, default=SCRIPT_DIR / "velmeshev_ucsc_meta.tsv")
    args = parser.parse_args()
    prepare(args.output_directory.resolve(), args.source_directory.resolve(), args.human_metadata.resolve())


if __name__ == "__main__":
    main()
