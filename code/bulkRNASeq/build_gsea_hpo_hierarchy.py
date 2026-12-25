"""Build the website HPO tree from exploratory GSEA terms and their ancestors."""

import argparse
import csv
import json
import math
import re
from pathlib import Path


def main() -> None:
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ontology", type=Path, default=base / "CHD_HPO_annotations" / "hp.obo")
    parser.add_argument("--results", type=Path, default=base / "GSEA_divergence_results")
    parser.add_argument("--output", type=Path, default=base / "GSEA_divergence_results" / "hpo-hierarchy.json")
    args = parser.parse_args()

    ontology_text = args.ontology.read_text(encoding="utf-8")
    version_match = re.search(r"^data-version: (.+)$", ontology_text, re.MULTILINE)
    if version_match is None:
        raise ValueError("HPO ontology has no data-version")
    terms = {}
    for block in ontology_text.split("\n[Term]\n")[1:]:
        identifier = re.search(r"^id: (HP:\d+)$", block, re.MULTILINE)
        name = re.search(r"^name: (.+)$", block, re.MULTILINE)
        if identifier is None or name is None:
            raise ValueError("Malformed HPO term block")
        terms[identifier.group(1)] = {
            "name": name.group(1),
            "parents": re.findall(r"^is_a: (HP:\d+)", block, re.MULTILINE),
        }

    selected = {"HP:0000001"}
    for region in ("cortex", "cerebellum"):
        with (args.results / f"gsea_{region}_HPO.csv").open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                if row["padj"] in ("", "NA"):
                    continue
                adjusted_p = float(row["padj"])
                if not math.isfinite(adjusted_p) or adjusted_p >= 0.25:
                    continue
                identifier = re.match(r"HP:\d+", row["pathway"])
                if identifier is None:
                    raise ValueError(f"Missing HPO ID: {row['pathway']}")
                selected.add(identifier.group())
    exploratory_terms = selected - {"HP:0000001"}
    pending = list(selected)
    while pending:
        identifier = pending.pop()
        if identifier not in terms:
            raise ValueError(f"GSEA term or ancestor absent from ontology: {identifier}")
        for parent in terms[identifier]["parents"]:
            if parent not in selected:
                selected.add(parent)
                pending.append(parent)
    nodes = {
        identifier: {"name": terms[identifier]["name"], "children": []}
        for identifier in sorted(selected)
    }
    for identifier in sorted(selected):
        for parent in terms[identifier]["parents"]:
            nodes[parent]["children"].append(identifier)
    output = {
        "root": "HP:0000001",
        "generated_from": (
            f"{version_match.group(1)}, restricted to GSEA terms with adjusted P < 0.25 "
            "and their ancestors"
        ),
        "nodes": nodes,
    }
    args.output.write_text(json.dumps(output, separators=(",", ":")), encoding="utf-8")
    print(f"Generated {len(nodes)} hierarchy nodes for {len(exploratory_terms)} exploratory HPO terms.")


if __name__ == "__main__":
    main()
