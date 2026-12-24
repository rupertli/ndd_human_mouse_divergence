# Four-study cortical enrichment

The existing Velmeshev/Di Bella adapters and trajectory outputs are not overwritten.
Wang 2025 and Gao 2025 adapters use the same six-class/raw-count contract.
All four enriched adapters link to their source count matrices; source files must
remain available. Wang uses `raw/X`, not normalized `X`; Gao uses integer-valued `X`.
Every count and feature index is checked and library sizes are recomputed in chunks.

## Python dependencies

The versions in `requirements.txt` were tested with Python 3.12.10.
Run from this directory, preferably in a virtual environment:

```powershell
python -m pip install -r .\requirements.txt
python -m unittest test_cortical_pipeline
```

The dependency file covers all Python scripts in this directory, including
the cerebellar analysis and Excel-summary utility.

## Preparation

```powershell
python .\enrich_cortical_datasets.py
```

This creates `cortical_enriched` with four adapters, checksums/QC, a dataset manifest,
explicit annotation mapping, age boundaries and donor/class/phase coverage.
The preparer refuses to overwrite existing adapters.

Wang NIH-prefixed and exact donor IDs are checked against the existing human atlas.
Overlapping Wang donors are retained in metadata but excluded from combined analysis.
This is a conservative donor-level exclusion, not proof of complete cross-study
deduplication. The original atlas already includes Herring, Ramos and Trevino data.
Native annotations and regions are preserved. New ambiguously multipotent
NEC/RG/glioblast/IPC-Glia populations are excluded; the original adapters' lineage
conventions remain unchanged. Non-microglial immune and non-isocortical Gao
populations are also excluded explicitly.

## Approved exploratory alignment

The baseline Workman 2013 model uses
`event_score = (ln(postconception_days) - constant) / slope`.
Human constant/slope: 3.167/3.720; mouse: 2.145/1.894.
Mouse postnatal age is converted using birth at PC18.5.
Human original `Age_(days)` and Wang's estimated postconception days are used
directly (no additional 14-day shift). Gao's `Age`, not `SynchronizedAge`, is used.

Source: <https://pmc.ncbi.nlm.nih.gov/articles/PMC3928428/table/T2/>

Five analyst-selected bins have score edges 0.20, 0.35, 0.50, 0.65, 0.80, 1.00.
Intervals are left-closed/right-open, except the last includes 1.00.
These are not published biological phases, and the baseline does not apply
the cortical-neurogenesis heterochrony interaction. Treat results as exploratory;
age uncertainty, birth-date assumptions and bin boundaries need sensitivity checks.
Out-of-range ages (including Gao P56 and human adolescence) remain in expression
and metadata tables, but are not extrapolated into shared trajectory phases.

Legacy phases are retained separately. Wang first trimester is not silently
relabelled as second trimester; later mouse ages are not mapped to human infancy
by matching birth labels. No automatic bin merging is performed.

## Enriched NDD run and legacy sensitivity

```powershell
python .\analyze_human_mouse_cortical_trajectories.py --dataset-manifest .\cortical_enriched\dataset_manifest.json --gene-file .\ndd_genes.txt --missing-gene-policy skip --output .\NDD_human_mouse_cortical_enriched --pseudobulk-cache-directory .\cortical_enriched\pseudobulk_cache --bootstrap 0 --skip-plots
python .\analyze_human_mouse_cortical_trajectories.py --dataset-manifest .\cortical_enriched\dataset_manifest.json --phase-schema legacy --gene-file .\ndd_genes.txt --missing-gene-policy skip --output .\NDD_human_mouse_cortical_enriched_legacy --pseudobulk-cache-directory .\cortical_enriched\pseudobulk_cache --bootstrap 0 --skip-plots
```

The default minimum is four common phases, not necessarily all five event bins.
Twenty cells per donor/pool-stage-class, twenty gene counts and twenty detected
cells per species/trajectory are required. Missing genes in any input are excluded
globally; missing reports identify the dataset. Symbol capitalization follows the
existing pipeline, not a newly validated one-to-one ortholog map.

Pseudobulks remain separate by dataset/donor/age/class; contributing study and
region labels are preserved. Regions within each donor are pooled, as in the
original pipeline. This is a mixed-region descriptive enrichment, not a matched-V1
or matched-PFC inference. Study effects, changing lineage composition, FACS
enrichment, and scRNA/snRNA differences can influence the metrics.
Cells/libraries are not treated as independent animals. No interaction p-values
or correlation p-values are reported for the combined mixed-replication analysis.
Local pickle caches are generated only by this script; never load untrusted caches.

Validate with `python -m unittest test_cortical_pipeline`.
