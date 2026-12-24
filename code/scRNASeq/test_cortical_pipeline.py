from __future__ import annotations

import tempfile
import unittest
import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

import developmental_trajectory_core as core
from analyze_human_mouse_cortical_trajectories import (
    PHASE_ORDER,
    add_integration_columns,
    plot_descriptive_gene_ranking,
    stage_phase_map,
)
from analyze_human_mouse_cerebellar_four_phase_trajectories import (
    add_integration_columns as add_cerebellar_integration_columns,
    make_descriptive,
)
from prepare_cortical_datasets import (
    human_phase,
    initialize_h5ad,
    normalize_barcode,
    write_csr,
    write_dataframe,
)
from enrich_cortical_datasets import (
    EVENT_EDGES,
    GAO_CLASSES,
    GAO_EXCLUSIONS,
    MODEL,
    PHASE_ORDER as EVENT_PHASE_ORDER,
    WANG_CLASSES,
    WANG_EXCLUSIONS,
    canonical_human_donor,
    checked_count_sums,
    event_alignment,
    map_classes,
    mouse_legacy_phase,
    mouse_pc_days,
    write_adapter,
)
from analyze_human_mouse_cortical_trajectories import (
    configure_manifest_dataset,
    load_manifest_inputs,
)


class CorticalAdapterTests(unittest.TestCase):
    def test_manifest_analysis_and_cached_legacy_rerun(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            entries = []
            for species in ("human", "mouse"):
                source = root / f"{species}_source.h5ad"
                adapter = root / f"{species}_adapter.h5ad"
                matrix = csr_matrix(np.asarray([[2, 6], [4, 8], [8, 8], [12, 4], [20, 2]]))
                with initialize_h5ad(source) as handle:
                    write_csr(handle.create_group("X"), matrix)
                    write_dataframe(handle.create_group("var"), pd.DataFrame({
                        "_index": ["g1", "g2"], "feature_name": ["CHD1", "CHD2"],
                    }), "_index")
                scores = (EVENT_EDGES[:-1] + EVENT_EDGES[1:]) / 2
                days = np.exp(MODEL[species]["constant"] + MODEL[species]["slope"] * scores)
                obs = pd.DataFrame({
                    "_index": [f"c{i}" for i in range(5)],
                    "author_stage": [f"stage{i}" for i in range(5)],
                    "postconception_days": days,
                    "legacy_development_phase": [
                        "early_prenatal", "early_prenatal", "mid_prenatal", "late_prenatal", "neonatal",
                    ],
                    "donor_id": [f"d{i}" for i in range(5)],
                    "sample_id": [f"lib{i}" for i in range(5)],
                    "batch": [f"lib{i}" for i in range(5)],
                    "cell_class": "excitatory_lineage", "native_dev_state": "IT",
                    "region": "VIS", "tissue": "neocortex", "sex": "F",
                    "assay": "10x", "replicate_type": "individual_donor",
                    "study": species, "exclusion_reason": "",
                })
                write_adapter(source, "X", adapter, obs, species, species)
                entries.append({
                    "species": species, "dataset_id": species, "path": adapter.name,
                    "replicate_column": "replicate_id",
                })
            manifest = root / "manifest.json"
            manifest.write_text(json.dumps({
                "phase_order": EVENT_PHASE_ORDER, "legacy_phase_order": PHASE_ORDER,
                "datasets": entries,
            }), encoding="utf-8")
            command = [
                sys.executable, str(Path(__file__).with_name("analyze_human_mouse_cortical_trajectories.py")),
                "--dataset-manifest", str(manifest), "--genes", "CHD1",
                "--min-cells", "1", "--min-total-gene-count", "1",
                "--min-detected-cells", "1", "--bootstrap", "0", "--skip-plots",
                "--pseudobulk-cache-directory", str(root / "cache"),
            ]
            for schema, n_phases in (("event", 5), ("legacy", 4)):
                output = root / schema
                result = subprocess.run(
                    command + ["--phase-schema", schema, "--output", str(output)],
                    capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                similarity = pd.read_csv(output / "trajectory_similarity.csv")
                self.assertEqual(similarity["n_common_phases"].tolist(), [n_phases])
                self.assertAlmostEqual(similarity["spearman_rho"].iloc[0], 1)
                coverage_table = pd.read_csv(output / "replicate_coverage.csv")
                self.assertEqual(coverage_table["n_cells"].sum(), 10)
                bulk = pd.read_csv(output / "donor_pool_pseudobulk.csv")
                self.assertEqual(set(bulk["dataset_id"]), {"human", "mouse"})
                self.assertFalse(similarity["interaction_p"].notna().any())

    def test_event_alignment_boundaries_and_no_adult_extrapolation(self) -> None:
        for species in ("human", "mouse"):
            parameters = MODEL[species]
            days = np.exp(parameters["constant"] + parameters["slope"] * EVENT_EDGES)
            scores, phases = event_alignment(species, days)
            np.testing.assert_allclose(scores, EVENT_EDGES)
            self.assertEqual(phases.tolist(), EVENT_PHASE_ORDER + [EVENT_PHASE_ORDER[-1]])
        _, phases = event_alignment("mouse", np.asarray([mouse_pc_days("P56")]))
        self.assertEqual(phases.tolist(), ["outside_alignment_range"])
        with self.assertRaises(ValueError):
            event_alignment("human", np.asarray([0, np.nan]))
        self.assertEqual(mouse_legacy_phase("P4"), "neonatal")
        self.assertEqual(mouse_legacy_phase("P5"), "mouse_only_postneonatal")
        with self.assertRaises(ValueError):
            mouse_pc_days("adult")

    def test_conservative_mapping_and_donor_overlap(self) -> None:
        classes, reasons = map_classes(
            pd.Series(["IPC-Glia", "OPC", "Radial glia"]), WANG_CLASSES, WANG_EXCLUSIONS,
        )
        self.assertEqual(classes.tolist(), ["excluded", "oligodendrocyte_lineage", "excluded"])
        self.assertEqual(reasons.iloc[0], "ambiguous_multipotent_progenitor")
        classes, _ = map_classes(pd.Series(["BAM NN", "Microglia NN"]), GAO_CLASSES, GAO_EXCLUSIONS)
        self.assertEqual(classes.tolist(), ["excluded", "microglia"])
        with self.assertRaises(ValueError):
            map_classes(pd.Series(["unrecognized"]), GAO_CLASSES, GAO_EXCLUSIONS)
        self.assertEqual(canonical_human_donor("NIH-5554"), canonical_human_donor("5554"))
        self.assertEqual(canonical_human_donor("GW27-2-7-18"), "GW27-2-7-18")

    def test_new_adapter_counts_mask_and_legacy_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.h5ad"
            adapter = Path(directory) / "adapter.h5ad"
            matrix = csr_matrix(np.asarray([[2, 0], [0, 7], [1, 1]], dtype=float))
            with initialize_h5ad(source) as handle:
                write_csr(handle.create_group("X"), matrix)
                write_dataframe(
                    handle.create_group("var"),
                    pd.DataFrame({"_index": ["g1", "g2"], "feature_name": ["Chd1", "Chd2"]}),
                    "_index",
                )
            obs = pd.DataFrame({
                "_index": ["c1", "c2", "c3"], "author_stage": ["P1"] * 3,
                "postconception_days": [19.5] * 3,
                "legacy_development_phase": ["neonatal"] * 3,
                "donor_id": ["mouse1"] * 3, "sample_id": ["lib1"] * 3,
                "batch": ["lib1"] * 3, "cell_class": ["excitatory_lineage"] * 3,
                "native_dev_state": ["IT"] * 3, "region": ["VIS"] * 3,
                "tissue": ["neocortex"] * 3, "sex": ["F"] * 3,
                "assay": ["10x"] * 3, "replicate_type": ["individual_donor"] * 3,
                "study": ["test"] * 3, "exclusion_reason": ["", "donor_overlap", ""],
            })
            write_adapter(source, "X", adapter, obs, "mouse", "test")
            with h5py.File(adapter, "r") as handle:
                np.testing.assert_array_equal(handle["obs/size_factor"][:], [2, 7, 2])
                self.assertIsInstance(handle.get("X", getlink=True), h5py.ExternalLink)
            saved = (core.PHASE_MAP, core.PHASE_ORDER, core.RESIDENT_CELL_TYPES)
            try:
                core.RESIDENT_CELL_TYPES = {"excitatory_lineage"}
                spec = core.DatasetSpec("mouse", adapter, "replicate_id")
                provenance = configure_manifest_dataset(spec, "legacy_development_phase")
                self.assertEqual(provenance["region"].tolist(), ["VIS"])
                table, _, _ = core.read_dataset_pseudobulk(
                    spec, [core.GeneSpec("CHD1", "CHD1", "Chd1")], ["cell_type"], 2,
                )
                self.assertEqual(table["phase"].tolist(), ["neonatal"])
                self.assertEqual(table["n_cells"].tolist(), [2])
                self.assertEqual(table["gene_count"].tolist(), [3])
                self.assertEqual(table["library_size"].tolist(), [4])
                manifest_path = Path(directory) / "manifest.json"
                manifest_path.write_text(json.dumps({
                    "phase_order": EVENT_PHASE_ORDER,
                    "legacy_phase_order": PHASE_ORDER,
                    "datasets": [
                        {"species": "human", "dataset_id": "h", "path": "human.h5ad", "replicate_column": "replicate_id"},
                        {"species": "mouse", "dataset_id": "m", "path": adapter.name, "replicate_column": "replicate_id"},
                    ],
                }), encoding="utf-8")
                specs, order, column = load_manifest_inputs(manifest_path, "legacy")
                self.assertEqual(order, PHASE_ORDER)
                self.assertEqual(column, "legacy_development_phase")
                self.assertEqual(specs[1].path, adapter.resolve())
            finally:
                core.PHASE_MAP, core.PHASE_ORDER, core.RESIDENT_CELL_TYPES = saved
            with h5py.File(source, "r+") as handle:
                handle["X/data"][0] = 1.5
                with self.assertRaises(ValueError):
                    checked_count_sums(handle["X"], block_nnz=2)

    def test_human_phase_boundaries(self) -> None:
        self.assertEqual(human_phase("GW20", 140, "2nd trimester"), "early_prenatal")
        self.assertEqual(human_phase("GW24", 168, "2nd trimester"), "mid_prenatal")
        self.assertEqual(human_phase("GW34", 238, "3rd trimester"), "late_prenatal")
        self.assertEqual(human_phase("2d", 282, "0-1 years"), "neonatal")
        self.assertEqual(
            human_phase("2 months", 340, "0-1 years"),
            "human_only_postneonatal",
        )

    def test_normalize_barcode_removes_only_terminal_suffix(self) -> None:
        self.assertEqual(normalize_barcode("AAAC-1"), "AAAC")
        self.assertEqual(normalize_barcode("sample-1_AAAC-1"), "sample-1_AAAC")

    def test_adapter_h5ad_contract_and_phase_map(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "adapter.h5ad"
            matrix = csr_matrix(np.asarray([[1, 0], [0, 2]], dtype=np.int32))
            obs = pd.DataFrame(
                {
                    "_index": ["cell1", "cell2"],
                    "author_stage": ["E10.5", "P1"],
                    "development_phase": ["early_prenatal", "neonatal"],
                    "donor_id": ["pool1", "pool2"],
                    "replicate_id": ["lib1", "lib2"],
                    "batch": ["lib1", "lib2"],
                    "cell_type": ["excitatory_lineage", "excitatory_lineage"],
                    "dev_state": ["apical_progenitor", "immature_neuron"],
                    "tissue": ["neocortex", "neocortex"],
                    "sex": ["unknown", "unknown"],
                    "assay": ["10x", "10x"],
                    "size_factor": [1.0, 2.0],
                }
            )
            var = pd.DataFrame(
                {"_index": ["gene1", "gene2"], "feature_name": ["Chd1", "Chd2"]}
            )
            with initialize_h5ad(path) as handle:
                write_csr(handle.create_group("X"), matrix)
                write_dataframe(handle.create_group("obs"), obs, "_index")
                write_dataframe(handle.create_group("var"), var, "_index")

            mapping, stages = stage_phase_map(path)
            self.assertEqual(mapping, {"E10.5": "early_prenatal", "P1": "neonatal"})
            self.assertEqual(stages, ["E10.5", "P1"])
            with h5py.File(path, "r") as handle:
                self.assertEqual(tuple(handle["X"].attrs["shape"]), (2, 2))
                self.assertEqual(
                    core.read_h5ad_column(handle["var"], "feature_name").tolist(),
                    ["Chd1", "Chd2"],
                )

    def test_integration_columns_are_stable(self) -> None:
        frame = add_integration_columns(pd.DataFrame({"gene": ["CHD1"]}))
        self.assertEqual(frame.loc[0, "brain_region"], "cerebrum")
        self.assertEqual(frame.loc[0, "analysis_scope"], "region_specific")
        self.assertEqual(frame.loc[0, "phase_set"], "shared_prenatal_neonatal")
        self.assertEqual(frame.loc[0, "integration_schema_version"], "1.0")
        self.assertEqual(PHASE_ORDER[-1], "neonatal")

    def test_cerebellar_descriptive_contract_matches_cortex(self) -> None:
        similarity = pd.DataFrame(
            {
                "spearman_rho": [-1.0],
                "z_rmse": [2.0],
                "direction_agreement": [0.0],
                "peak_phase_distance": [3],
                "interaction_p": [0.01],
                "interaction_partial_r2": [0.9],
                "difference_significance": ["significant"],
            }
        )
        result = make_descriptive(similarity)
        self.assertAlmostEqual(result.loc[0, "descriptive_divergence_score"], 5.0)
        self.assertTrue(pd.isna(result.loc[0, "interaction_p"]))
        self.assertTrue(pd.isna(result.loc[0, "interaction_partial_r2"]))
        self.assertEqual(
            result.loc[0, "inference_status"],
            "descriptive_matched_four_phase",
        )
        integrated = add_cerebellar_integration_columns(result)
        self.assertEqual(integrated.loc[0, "brain_region"], "cerebellum")
        self.assertEqual(integrated.loc[0, "phase_set"], "shared_prenatal_neonatal")

    def test_large_rankings_plot_only_requested_gene_count(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            ranking = pd.DataFrame(
                {
                    "resolution": ["cell_type"] * 100,
                    "gene": [f"GENE{index}" for index in range(100)],
                    "max_descriptive_divergence_score": np.arange(100, dtype=float),
                }
            )
            plot_descriptive_gene_ranking(ranking, Path(directory), max_genes=10)
            self.assertTrue(
                (Path(directory) / "gene_descriptive_divergence_cell_type.png").is_file()
            )


if __name__ == "__main__":
    unittest.main()
