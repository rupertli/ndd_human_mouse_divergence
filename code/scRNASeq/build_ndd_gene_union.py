#!/usr/bin/env python
"""Build an auditable NDD/ASD gene union from local SysNDD, SFARI, and DBD files."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


SYSNDD_CATEGORIES = {"Definitive", "Moderate", "Limited"}
DBD_PHENOTYPES = [
    "ID?DD",
    "Autism",
    "ADHD",
    "Epilepsy",
    "Schizophrenia",
    "Bipolar Disorder",
    "CP",
]


def normalize_gene(values: pd.Series) -> pd.Series:
    return values.astype("string").str.strip().str.upper()


def joined_unique(values: pd.Series) -> str:
    return "|".join(sorted(set(values.dropna().astype(str)) - {"", "nan"}))


def build_union(input_dir: Path) -> pd.DataFrame:
    sysndd = pd.read_excel(input_dir / "sysndd_gene_table.xlsx", sheet_name="data")
    sysndd["gene"] = normalize_gene(sysndd["symbol"])
    sysndd = sysndd.loc[
        sysndd["entities_ndd_phenotype_word"].astype(str).str.casefold().eq("yes")
        & sysndd["entities_category"].isin(SYSNDD_CATEGORIES)
        & sysndd["gene"].notna()
    ]
    sys_summary = (
        sysndd.groupby("gene", observed=True)
        .agg(
            sysndd_categories=("entities_category", joined_unique),
            sysndd_entities=("entities_entity_id", "nunique"),
        )
        .reset_index()
    )
    sys_summary["in_sysndd"] = True

    sfari_path = next(input_dir.glob("SFARI-Gene_genes_*.xlsx"))
    sfari = pd.read_excel(sfari_path, sheet_name=0)
    sfari["gene"] = normalize_gene(sfari["gene-symbol"])
    sfari = sfari.loc[sfari["gene"].notna()]
    sfari_summary = (
        sfari.groupby("gene", observed=True)
        .agg(
            sfari_gene_score=("gene-score", "min"),
            sfari_reports=("number-of-reports", "max"),
            sfari_genetic_category=("genetic-category", joined_unique),
            sfari_syndromic=("syndromic", "max"),
        )
        .reset_index()
    )
    sfari_summary["in_sfari"] = True

    dbd = pd.read_excel(input_dir / "DBD-Genes-Full-Data.xlsx")
    dbd["gene"] = normalize_gene(dbd["Gene"])
    dbd = dbd.loc[dbd["gene"].notna() & dbd[DBD_PHENOTYPES].notna().any(axis=1)]
    dbd_rows = []
    for gene, group in dbd.groupby("gene", observed=True):
        phenotypes = [
            phenotype
            for phenotype in DBD_PHENOTYPES
            if group[phenotype].notna().any()
        ]
        dbd_rows.append(
            {
                "gene": gene,
                "dbd_phenotypes": "|".join(phenotypes),
                "dbd_records": len(group),
                "in_dbd": True,
            }
        )
    dbd_summary = pd.DataFrame(dbd_rows)

    genes = sorted(
        set(sys_summary["gene"]) | set(sfari_summary["gene"]) | set(dbd_summary["gene"])
    )
    result = pd.DataFrame({"gene": genes})
    for table in (sys_summary, sfari_summary, dbd_summary):
        result = result.merge(table, on="gene", how="left", validate="one_to_one")
    for column in ("in_sysndd", "in_sfari", "in_dbd"):
        result[column] = result[column].map(
            lambda value: bool(value) if pd.notna(value) else False
        )
    result["source_count"] = result[["in_sysndd", "in_sfari", "in_dbd"]].sum(axis=1)
    result["sources"] = result.apply(
        lambda row: "|".join(
            source
            for source, column in (
                ("SysNDD", "in_sysndd"),
                ("SFARI", "in_sfari"),
                ("DBD", "in_dbd"),
            )
            if row[column]
        ),
        axis=1,
    )
    return result.sort_values(["source_count", "gene"], ascending=[False, True])


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=script_dir.parent / "NDD-ASD gene list" / "NDD-ASD gene list",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=script_dir / "NDD_human_mouse_trajectory",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    genes = build_union(args.input_dir.resolve())
    genes.to_csv(args.output_dir / "ndd_gene_provenance.csv", index=False)
    (args.output_dir / "ndd_genes.txt").write_text(
        "\n".join(genes["gene"]) + "\n",
        encoding="utf-8",
    )
    print(f"NDD/ASD union genes: {len(genes):,}")
    print(genes["source_count"].value_counts().sort_index(ascending=False).to_string())


if __name__ == "__main__":
    main()
