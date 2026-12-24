#!/usr/bin/env python
"""Prepare analysis adapters for the Velmeshev human and Di Bella mouse cortex data."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix, csr_matrix, vstack


SCRIPT_DIR = Path(__file__).resolve().parent
STRING_DTYPE = h5py.string_dtype("utf-8")

MOUSE_LIBRARIES = (
    ("GSM5277843", "GSM5277843_E10_v1_filtered_feature_bc_matrix.h5", "E10_v1", "E10.5", "early_prenatal"),
    ("GSM4635072", "GSM4635072_E11_5_filtered_gene_bc_matrices_h5.h5", "E11_5", "E11.5", "early_prenatal"),
    ("GSM4635073", "GSM4635073_E12_5_filtered_gene_bc_matrices_h5.h5", "E12_5", "E12.5", "early_prenatal"),
    ("GSM4635074", "GSM4635074_E13_5_filtered_gene_bc_matrices_h5.h5", "E13_5", "E13.5", "mid_prenatal"),
    ("GSM4635075", "GSM4635075_E14_5_filtered_gene_bc_matrices_h5.h5", "E14_5", "E14.5", "mid_prenatal"),
    ("GSM4635076", "GSM4635076_E15_5_S1_filtered_gene_bc_matrices_h5.h5", "E15_5", "E15.5", "mid_prenatal"),
    ("GSM4635077", "GSM4635077_E16_filtered_gene_bc_matrices_h5.h5", "E16_5", "E16.5", "late_prenatal"),
    ("GSM5277844", "GSM5277844_E17_5_filtered_feature_bc_matrix.h5", "E17_5", "E17.5", "late_prenatal"),
    ("GSM4635078", "GSM4635078_E18_5_S1_filtered_gene_bc_matrices_h5.h5", "E18_5_S1", "E18.5", "late_prenatal"),
    ("GSM4635079", "GSM4635079_E18_S3_filtered_gene_bc_matrices_h5.h5", "E18_S3", "E18.5", "late_prenatal"),
    ("GSM4635080", "GSM4635080_P1_S1_filtered_gene_bc_matrices_h5.h5", "P1_S1", "P1", "neonatal"),
    ("GSM4635081", "GSM4635081_P1_S2_filtered_gene_bc_matrices_h5.h5", "P1_S2", "P1", "neonatal"),
    ("GSM5277845", "GSM5277845_P4_filtered_feature_bc_matrix.h5", "P4", "P4", "neonatal"),
)

HUMAN_CELL_CLASS = {
    "ExNeu": "excitatory_lineage",
    "IN": "inhibitory_lineage",
    "AST": "astroglial_lineage",
    "GLIALPROG": "astroglial_lineage",
    "OL": "oligodendrocyte_lineage",
    "OPC": "oligodendrocyte_lineage",
    "MG": "microglia",
    "VASC": "vascular",
    "OUT": "excluded",
}

MOUSE_CELL_CLASS = {
    "Apical progenitors": "excitatory_lineage",
    "Intermediate progenitors": "excitatory_lineage",
    "UL CPN": "excitatory_lineage",
    "Layer 4": "excitatory_lineage",
    "CThPN": "excitatory_lineage",
    "DL CPN": "excitatory_lineage",
    "DL_CPN_1": "excitatory_lineage",
    "DL_CPN_2": "excitatory_lineage",
    "SCPN": "excitatory_lineage",
    "Layer 6b": "excitatory_lineage",
    "Migrating neurons": "excitatory_lineage",
    "Immature neurons": "excitatory_lineage",
    "Cajal Retzius cells": "excitatory_lineage",
    "NP": "excitatory_lineage",
    "Interneurons": "inhibitory_lineage",
    "Astrocytes": "astroglial_lineage",
    "Cycling glial cells": "astroglial_lineage",
    "Oligodendrocytes": "oligodendrocyte_lineage",
    "Microglia": "microglia",
    "VLMC": "vascular",
    "Endothelial cells": "vascular",
    "Pericytes": "vascular",
}


def sha256(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_barcode(value: str) -> str:
    return re.sub(r"-1$", "", value)


def slug(value: str) -> str:
    result = re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")
    return result or "unknown"


def human_phase(age: str, age_days: float, age_range: str) -> str:
    if age_range == "2nd trimester":
        return "early_prenatal" if age_days <= 140 else "mid_prenatal"
    if age_range == "3rd trimester":
        return "late_prenatal"
    if age_range == "0-1 years" and age_days <= 308:
        return "neonatal"
    return "human_only_postneonatal"


def write_strings(group: h5py.Group, name: str, values: pd.Series | np.ndarray) -> None:
    array = np.asarray(values, dtype=object)
    group.create_dataset(name, data=array, dtype=STRING_DTYPE, compression="gzip", compression_opts=1)


def read_h5ad_column(group: h5py.Group, name: str) -> np.ndarray:
    node = group[name]
    if isinstance(node, h5py.Group):
        if "categories" not in node or "codes" not in node:
            raise ValueError(f"Unsupported encoded column: {group.name}/{name}")
        categories = read_string_array(node["categories"][:])
        codes = node["codes"][:]
        result = np.full(codes.shape, "", dtype=object)
        valid = codes >= 0
        result[valid] = categories[codes[valid]]
        return result
    values = node[:]
    if values.dtype.kind in {"S", "O", "U"}:
        return read_string_array(values)
    return values


def read_string_array(values: np.ndarray) -> np.ndarray:
    return np.asarray(
        [value.decode() if isinstance(value, bytes) else str(value) for value in values],
        dtype=object,
    )


def write_dataframe(group: h5py.Group, frame: pd.DataFrame, index_name: str) -> None:
    group.attrs["encoding-type"] = "dataframe"
    group.attrs["encoding-version"] = "0.2.0"
    group.attrs["_index"] = index_name
    group.attrs["column-order"] = np.asarray(
        [column for column in frame.columns if column != index_name],
        dtype=STRING_DTYPE,
    )
    for column in frame.columns:
        values = frame[column]
        if pd.api.types.is_bool_dtype(values):
            group.create_dataset(column, data=values.to_numpy(bool), compression="gzip", compression_opts=1)
        elif pd.api.types.is_numeric_dtype(values):
            group.create_dataset(column, data=values.to_numpy(), compression="gzip", compression_opts=1)
        else:
            write_strings(group, column, values.fillna("").astype(str).to_numpy())


def write_csr(group: h5py.Group, matrix: csr_matrix) -> None:
    matrix = matrix.tocsr()
    group.attrs["encoding-type"] = "csr_matrix"
    group.attrs["encoding-version"] = "0.1.0"
    group.attrs["shape"] = np.asarray(matrix.shape, dtype=np.int64)
    group.create_dataset("data", data=matrix.data, compression="gzip", compression_opts=1, shuffle=True)
    group.create_dataset("indices", data=matrix.indices, compression="gzip", compression_opts=1, shuffle=True)
    group.create_dataset("indptr", data=matrix.indptr, compression="gzip", compression_opts=1, shuffle=True)


def initialize_h5ad(path: Path) -> h5py.File:
    path.parent.mkdir(parents=True, exist_ok=True)
    handle = h5py.File(path, "w")
    handle.attrs["encoding-type"] = "anndata"
    handle.attrs["encoding-version"] = "0.1.0"
    for name in ("layers", "obsm", "obsp", "uns", "varm", "varp"):
        group = handle.create_group(name)
        group.attrs["encoding-type"] = "dict"
        group.attrs["encoding-version"] = "0.1.0"
    return handle


def csr_row_sums(matrix: h5py.Group, block_rows: int = 10_000) -> np.ndarray:
    n_rows, n_columns = (int(value) for value in matrix.attrs["shape"])
    indptr = matrix["indptr"][:]
    result = np.zeros(n_rows, dtype=np.float64)
    for start in range(0, n_rows, block_rows):
        end = min(start + block_rows, n_rows)
        value_start = int(indptr[start])
        value_end = int(indptr[end])
        block = csr_matrix(
            (
                matrix["data"][value_start:value_end],
                matrix["indices"][value_start:value_end],
                indptr[start : end + 1] - value_start,
            ),
            shape=(end - start, n_columns),
        )
        result[start:end] = np.asarray(block.sum(axis=1)).ravel()
    return result


def prepare_human(source: Path, metadata_path: Path, output: Path, qc_path: Path) -> None:
    metadata = pd.read_csv(metadata_path, sep="\t", low_memory=False)
    required = {
        "Cell_ID", "Age", "Age_(days)", "Age_Range", "Chemistry", "Dataset",
        "Individual", "Region", "Region_Broad", "Sample", "Seurat_clusters", "Sex", "Lineage",
    }
    missing = sorted(required - set(metadata.columns))
    if missing:
        raise ValueError(f"Human metadata is missing columns: {missing}")
    if not metadata["Cell_ID"].is_unique:
        raise ValueError("Human metadata Cell_ID values are not unique")

    with h5py.File(source, "r") as source_handle:
        source_ids = read_h5ad_column(source_handle["obs"], "_index")
        if not np.array_equal(metadata["Cell_ID"].astype(str).to_numpy(), source_ids):
            raise ValueError("Human UCSC metadata order does not exactly match the H5AD obs index")
        raw = source_handle["raw/X"]
        if raw.attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("Human raw/X must be CSR encoded")
        library_size = csr_row_sums(raw)
        raw_shape = tuple(int(value) for value in raw.attrs["shape"])

    metadata["development_phase"] = [
        human_phase(str(age), float(days), str(age_range))
        for age, days, age_range in zip(
            metadata["Age"], metadata["Age_(days)"], metadata["Age_Range"]
        )
    ]
    metadata["cell_class"] = metadata["Lineage"].map(HUMAN_CELL_CLASS).fillna("excluded")
    region_excluded = metadata["Region_Broad"].isin({"GE", "CGE", "LGE", "MGE"})
    metadata["analysis_include"] = (~region_excluded) & (metadata["cell_class"] != "excluded")
    metadata["cell_class"] = metadata["cell_class"].where(metadata["analysis_include"], "excluded")
    metadata["cross_species_state"] = metadata["cell_class"]

    obs = pd.DataFrame(
        {
            "_index": metadata["Cell_ID"].astype(str),
            "author_stage": metadata["Age"].astype(str),
            "development_phase": metadata["development_phase"],
            "donor_id": metadata["Individual"].astype(str),
            "replicate_id": metadata["Individual"].astype(str),
            "sample_id": metadata["Sample"].astype(str),
            "batch": metadata["Dataset"].astype(str) + "|" + metadata["Chemistry"].astype(str),
            "cell_type": metadata["cell_class"],
            "cell_class": metadata["cell_class"],
            "dev_state": metadata["Lineage"].astype(str) + "_cluster_" + metadata["Seurat_clusters"].astype(str),
            "cross_species_state": metadata["cross_species_state"],
            "native_cell_type": metadata["Lineage"].astype(str),
            "native_dev_state": metadata["Seurat_clusters"].astype(str),
            "tissue": metadata["Region_Broad"].astype(str),
            "region": metadata["Region"].astype(str),
            "sex": metadata["Sex"].astype(str).str.lower(),
            "assay": metadata["Chemistry"].astype(str),
            "size_factor": library_size,
            "brain_region": "cerebrum",
            "replicate_type": "individual_donor",
            "study": metadata["Dataset"].astype(str),
            "analysis_include": metadata["analysis_include"].to_numpy(bool),
        }
    )

    with h5py.File(source, "r") as source_handle, initialize_h5ad(output) as output_handle:
        relative_source = os.path.relpath(source, output.parent).replace("\\", "/")
        output_handle["X"] = h5py.ExternalLink(relative_source, "/raw/X")
        write_dataframe(output_handle.create_group("obs"), obs, "_index")
        source_var = source_handle["raw/var"]
        var_index = read_h5ad_column(source_var, "_index")
        feature_name = read_h5ad_column(source_var, "feature_name")
        var = pd.DataFrame({"_index": var_index, "feature_name": feature_name})
        write_dataframe(output_handle.create_group("var"), var, "_index")

    with h5py.File(output, "r") as check:
        if tuple(int(value) for value in check["X"].attrs["shape"]) != raw_shape:
            raise ValueError("Human adapter X shape does not match source raw/X")

    qc = {
        "species": "human",
        "brain_region": "cerebrum",
        "source_file": str(source.resolve()),
        "source_sha256": sha256(source),
        "metadata_file": str(metadata_path.resolve()),
        "metadata_sha256": sha256(metadata_path),
        "output_file": str(output.resolve()),
        "matrix_storage": "HDF5 external link to source /raw/X",
        "cells_total": int(len(obs)),
        "cells_analysis_include": int(obs["analysis_include"].sum()),
        "features": int(raw_shape[1]),
        "donors": int(obs.loc[obs["analysis_include"], "replicate_id"].nunique()),
        "phase_counts": obs.loc[obs["analysis_include"], "development_phase"].value_counts().to_dict(),
        "cell_class_counts": obs.loc[obs["analysis_include"], "cell_class"].value_counts().to_dict(),
    }
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    qc_path.write_text(json.dumps(qc, indent=2), encoding="utf-8")


def load_mouse_annotations(directory: Path) -> pd.DataFrame:
    columns = {}
    cells = None
    for name in ("Gral_cellType", "New_cellType", "biosample_id", "donor_id", "orig_ident"):
        payload = json.loads((directory / f"{name}.json").read_text(encoding="utf-8"))["data"]
        if cells is None:
            cells = payload["cells"]
        elif payload["cells"] != cells:
            raise ValueError(f"Mouse annotation order differs for {name}")
        columns[name] = payload["annotations"]
    frame = pd.DataFrame(columns, index=[normalize_barcode(value) for value in cells])
    if not frame.index.is_unique:
        raise ValueError("Normalized mouse Portal cell identifiers are not unique")
    return frame


def prepare_mouse(
    raw_directory: Path,
    annotation_directory: Path,
    output: Path,
    qc_path: Path,
) -> None:
    annotations = load_mouse_annotations(annotation_directory)
    matrices = []
    observations = []
    gene_ids = None
    gene_names = None
    library_qc = []

    for accession, filename, prefix, stage, phase in MOUSE_LIBRARIES:
        path = raw_directory / filename
        if not path.is_file():
            raise FileNotFoundError(path)
        with h5py.File(path, "r") as handle:
            group = handle["mm10"]
            current_gene_ids = group["genes"][:]
            current_gene_names = group["gene_names"][:]
            if gene_ids is None:
                gene_ids = current_gene_ids
                gene_names = current_gene_names
            elif not np.array_equal(gene_ids, current_gene_ids) or not np.array_equal(
                gene_names, current_gene_names
            ):
                raise ValueError(f"Mouse feature order differs in {path}")

            barcodes = [
                value.decode() if isinstance(value, bytes) else str(value)
                for value in group["barcodes"][:]
            ]
            portal_ids = [f"{prefix}_{normalize_barcode(value)}" for value in barcodes]
            matched = np.asarray([value in annotations.index for value in portal_ids])
            matched_columns = np.flatnonzero(matched)
            selected_annotations = annotations.loc[np.asarray(portal_ids)[matched]].copy()
            selected_annotations["portal_cell_id"] = np.asarray(portal_ids)[matched]
            selected_annotations["original_barcode"] = np.asarray(barcodes)[matched]
            selected_annotations["accession"] = accession
            selected_annotations["library_id"] = prefix
            selected_annotations["author_stage"] = stage
            selected_annotations["development_phase"] = phase

            matrix = csc_matrix(
                (
                    group["data"][:],
                    group["indices"][:],
                    group["indptr"][:],
                ),
                shape=tuple(int(value) for value in group["shape"][:]),
            )
            selected_matrix = matrix[:, matched_columns].transpose().tocsr()
            cell_types = selected_annotations["New_cellType"].astype(str)
            cell_class = cell_types.map(MOUSE_CELL_CLASS).fillna("excluded")
            include = cell_class != "excluded"
            selected_matrix = selected_matrix[include.to_numpy()]
            selected_annotations = selected_annotations.loc[include].copy()
            selected_annotations["cell_class"] = cell_class.loc[include].to_numpy()
            matrices.append(selected_matrix)
            observations.append(selected_annotations)
            library_qc.append(
                {
                    "accession": accession,
                    "library_id": prefix,
                    "stage": stage,
                    "raw_cells": len(barcodes),
                    "portal_matched_cells": int(matched.sum()),
                    "analysis_cells": int(include.sum()),
                    "match_fraction": float(matched.mean()),
                }
            )

    matrix = vstack(matrices, format="csr")
    metadata = pd.concat(observations, ignore_index=True)
    if matrix.shape[0] != len(metadata):
        raise ValueError("Mouse matrix rows do not match metadata rows")

    cell_ids = metadata["portal_cell_id"].astype(str)
    obs = pd.DataFrame(
        {
            "_index": cell_ids,
            "author_stage": metadata["author_stage"].astype(str),
            "development_phase": metadata["development_phase"].astype(str),
            "donor_id": metadata["donor_id"].astype(str),
            "individual_id": metadata["library_id"].astype(str),
            "replicate_id": metadata["library_id"].astype(str),
            "sample_id": metadata["biosample_id"].astype(str),
            "batch": metadata["library_id"].astype(str),
            "cell_type": metadata["cell_class"].astype(str),
            "cell_class": metadata["cell_class"].astype(str),
            "dev_state": metadata["New_cellType"].map(slug),
            "cross_species_state": metadata["New_cellType"].map(slug),
            "native_cell_type": metadata["Gral_cellType"].astype(str),
            "native_dev_state": metadata["New_cellType"].astype(str),
            "tissue": "neocortex",
            "region": "prospective_somatosensory_neocortex",
            "sex": "unknown",
            "assay": "10x_3prime",
            "size_factor": np.asarray(matrix.sum(axis=1)).ravel().astype(np.float64),
            "brain_region": "cerebrum",
            "replicate_type": "pooled_library",
            "study": "Di_Bella_2021",
            "analysis_include": True,
        }
    )
    decoded_gene_ids = [
        value.decode() if isinstance(value, bytes) else str(value) for value in gene_ids
    ]
    decoded_gene_names = [
        value.decode() if isinstance(value, bytes) else str(value) for value in gene_names
    ]
    var = pd.DataFrame({"_index": decoded_gene_ids, "feature_name": decoded_gene_names})

    with initialize_h5ad(output) as handle:
        write_csr(handle.create_group("X"), matrix)
        write_dataframe(handle.create_group("obs"), obs, "_index")
        write_dataframe(handle.create_group("var"), var, "_index")

    qc = {
        "species": "mouse",
        "brain_region": "cerebrum",
        "raw_directory": str(raw_directory.resolve()),
        "annotation_directory": str(annotation_directory.resolve()),
        "output_file": str(output.resolve()),
        "cells_analysis_include": int(len(obs)),
        "features": int(matrix.shape[1]),
        "replicates": int(obs["replicate_id"].nunique()),
        "replicate_type": "pooled_library",
        "phase_counts": obs["development_phase"].value_counts().to_dict(),
        "cell_class_counts": obs["cell_class"].value_counts().to_dict(),
        "libraries": library_qc,
    }
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    qc_path.write_text(json.dumps(qc, indent=2), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("human", "mouse", "all"), default="all")
    parser.add_argument(
        "--human-source",
        type=Path,
        default=SCRIPT_DIR / "2001fbc7-de84-4e84-9a76-4290bcd65415.h5ad",
    )
    parser.add_argument(
        "--human-metadata",
        type=Path,
        default=SCRIPT_DIR / "velmeshev_ucsc_meta.tsv",
    )
    parser.add_argument(
        "--mouse-raw-directory",
        type=Path,
        default=SCRIPT_DIR / "dibella_mouse_raw",
    )
    parser.add_argument(
        "--mouse-annotation-directory",
        type=Path,
        default=SCRIPT_DIR / "dibella_mouse_metadata",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=SCRIPT_DIR / "cortical_processed",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)
    if args.species in {"human", "all"}:
        prepare_human(
            args.human_source.resolve(),
            args.human_metadata.resolve(),
            args.output_directory / "human_prenatal_postnatal_cortex.h5ad",
            args.output_directory / "human_adapter_qc.json",
        )
    if args.species in {"mouse", "all"}:
        prepare_mouse(
            args.mouse_raw_directory.resolve(),
            args.mouse_annotation_directory.resolve(),
            args.output_directory / "mouse_prenatal_postnatal_neocortex.h5ad",
            args.output_directory / "mouse_adapter_qc.json",
        )


if __name__ == "__main__":
    main()
