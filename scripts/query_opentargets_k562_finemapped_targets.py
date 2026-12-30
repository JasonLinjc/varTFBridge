#!/usr/bin/env python
"""Map K562 FOODIE fine-mapped variants to Open Targets E2G genes.

The Open Targets GraphQL ``Variant.enhancerToGenes`` field is queried in
alias-based batches. All returned links are retained. A context-aware primary
target is selected by preferring K562, then hematopoietic biosamples, then the
highest-scoring link from any available biosample.
"""

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd


DEFAULT_ENDPOINT = "https://api.platform.opentargets.org/api/v4/graphql"
HEMATOPOIETIC_TERMS = (
    "hematopo",
    "blood",
    "eryth",
    "lymph",
    "leuk",
    "myelo",
    "monocyte",
    "macrophage",
    "megakary",
    "bone marrow",
    "b cell",
    "b-cell",
    "t cell",
    "t-cell",
)

VARIANT_FIELDS = """
id
rsIds
enhancerToGenes {
  count
  rows {
    datasourceId
    intervalType
    chromosome
    start
    end
    distanceToTss
    biosampleName
    score
    studyId
    target { id approvedSymbol approvedName }
    resourceScore { name value }
  }
}
"""


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", required=True, help="Fine-mapped summary CSV")
    parser.add_argument("--out-dir", required=True, help="Output directory")
    parser.add_argument("--endpoint", default=DEFAULT_ENDPOINT)
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--retries", type=int, default=5)
    return parser.parse_args()


def canonical_variant_id(row):
    chromosome = str(row.harmonized_chromosome).removeprefix("chr")
    position = int(row.harmonized_position) + 1
    return "_".join(
        [chromosome, str(position), row.reference_allele, row.alternate_allele]
    )


def load_variants(path):
    variants = pd.read_csv(path)
    required = {
        "variant_id",
        "harmonized_chromosome",
        "harmonized_position",
        "reference_allele",
        "alternate_allele",
    }
    missing = required - set(variants.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    variants = variants.copy()
    variants["opentargets_variant_id"] = variants.apply(canonical_variant_id, axis=1)
    if variants["opentargets_variant_id"].duplicated().any():
        raise ValueError("Canonical Open Targets variant identifiers are not unique")
    return variants


def build_batch_query(batch):
    declarations = []
    fields = []
    variables = {}
    for index, variant_id in enumerate(batch):
        alias = f"v{index}"
        variable = f"id{index}"
        declarations.append(f"${variable}: String!")
        fields.append(
            f"{alias}: variant(variantId: ${variable}) {{ {VARIANT_FIELDS} }}"
        )
        variables[variable] = variant_id
    query = f"query Batch({', '.join(declarations)}) {{ {' '.join(fields)} }}"
    return query, variables


def post_graphql(endpoint, query, variables, retries):
    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    request = urllib.request.Request(
        endpoint,
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "varTFBridge/1.0"},
        method="POST",
    )
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(request, timeout=60) as response:
                result = json.load(response)
            if result.get("errors"):
                raise RuntimeError(json.dumps(result["errors"]))
            return result["data"]
        except (urllib.error.URLError, TimeoutError, RuntimeError) as error:
            if attempt + 1 == retries:
                raise RuntimeError(f"Open Targets query failed: {error}") from error
            time.sleep(2 ** attempt)
    raise AssertionError("Unreachable retry state")


def query_variants(variant_ids, endpoint, batch_size, retries):
    records = {}
    for offset in range(0, len(variant_ids), batch_size):
        batch = variant_ids[offset : offset + batch_size]
        query, variables = build_batch_query(batch)
        data = post_graphql(endpoint, query, variables, retries)
        for index, requested_id in enumerate(batch):
            records[requested_id] = data[f"v{index}"]
        print(f"Queried {min(offset + len(batch), len(variant_ids))}/{len(variant_ids)}")
    return records


def classify_context(biosample):
    name = str(biosample).lower()
    if "k562" in name:
        return "K562"
    if any(term in name for term in HEMATOPOIETIC_TERMS):
        return "hematopoietic"
    return "other"


def flatten_links(variants, records):
    variant_metadata = variants.set_index("opentargets_variant_id").to_dict("index")
    rows = []
    for requested_id, record in records.items():
        if not record:
            continue
        metadata = variant_metadata[requested_id]
        for link in record["enhancerToGenes"]["rows"]:
            resource_scores = {
                item["name"]: item["value"] for item in link.get("resourceScore", [])
            }
            target = link["target"]
            rows.append(
                {
                    "variant_id": metadata["variant_id"],
                    "opentargets_variant_id": requested_id,
                    "opentargets_resolved_id": record["id"],
                    "opentargets_rsids": ";".join(record.get("rsIds") or []),
                    "target_id": target["id"],
                    "target_symbol": target["approvedSymbol"],
                    "target_name": target["approvedName"],
                    "score": link["score"],
                    "biosample_name": link["biosampleName"],
                    "context_class": classify_context(link["biosampleName"]),
                    "distance_to_tss": link["distanceToTss"],
                    "interval_type": link["intervalType"],
                    "element_chromosome": link["chromosome"],
                    "element_start": link["start"],
                    "element_end": link["end"],
                    "datasource_id": link["datasourceId"],
                    "study_id": link["studyId"],
                    "dnase_resource_score": resource_scores.get("DNase"),
                    "hic_contact_resource_score": resource_scores.get("HiC_contacts"),
                }
            )
    return pd.DataFrame(rows)


def collapse_target_links(links):
    if links.empty:
        return links
    order = {"K562": 0, "hematopoietic": 1, "other": 2}
    collapsed = links.copy()
    collapsed["context_order"] = collapsed["context_class"].map(order)
    collapsed = collapsed.sort_values(
        ["variant_id", "target_id", "context_order", "score"],
        ascending=[True, True, True, False],
    )
    return collapsed.drop_duplicates(["variant_id", "target_id"], keep="first")


def format_targets(frame):
    ordered = frame.sort_values("score", ascending=False)
    return ";".join(
        f"{row.target_symbol}:{row.score:.6g}@{row.biosample_name}"
        for row in ordered.itertuples()
    )


def summarize_variants(variants, links):
    collapsed = collapse_target_links(links)
    summaries = []
    for row in variants.itertuples(index=False):
        subset = collapsed[collapsed["variant_id"].eq(row.variant_id)]
        result = {
            "variant_id": row.variant_id,
            "opentargets_variant_id": row.opentargets_variant_id,
            "opentargets_variant_found": row.opentargets_variant_id
            in set(links.get("opentargets_variant_id", [])),
            "n_opentargets_target_genes": int(subset["target_id"].nunique()),
        }
        if subset.empty:
            result.update(
                {
                    "selected_target_symbol": pd.NA,
                    "selected_target_id": pd.NA,
                    "selected_target_score": pd.NA,
                    "selected_context_class": "no_E2G_link",
                    "selected_biosample": pd.NA,
                    "selected_distance_to_tss": pd.NA,
                    "second_target_symbol": pd.NA,
                    "second_target_score": pd.NA,
                    "top_minus_second_score": pd.NA,
                    "all_target_links": pd.NA,
                }
            )
            summaries.append(result)
            continue

        if subset["context_class"].eq("K562").any():
            selected_context = "K562"
        elif subset["context_class"].eq("hematopoietic").any():
            selected_context = "hematopoietic"
        else:
            selected_context = "other"
        candidates = subset[subset["context_class"].eq(selected_context)].sort_values(
            "score", ascending=False
        )
        primary = candidates.iloc[0]
        second = candidates.iloc[1] if len(candidates) > 1 else None
        result.update(
            {
                "selected_target_symbol": primary["target_symbol"],
                "selected_target_id": primary["target_id"],
                "selected_target_score": primary["score"],
                "selected_context_class": selected_context,
                "selected_biosample": primary["biosample_name"],
                "selected_distance_to_tss": primary["distance_to_tss"],
                "second_target_symbol": (
                    second["target_symbol"] if second is not None else pd.NA
                ),
                "second_target_score": second["score"] if second is not None else pd.NA,
                "top_minus_second_score": (
                    primary["score"] - second["score"]
                    if second is not None
                    else pd.NA
                ),
                "all_target_links": format_targets(subset),
            }
        )
        summaries.append(result)
    summary = pd.DataFrame(summaries)
    metadata_columns = [
        "variant_id",
        "Chromosome",
        "Start",
        "End",
        "A1",
        "A2",
        "freq",
        "footprint_region",
        "top_trait",
        "max_PIP",
        "traits",
        "trait_PIPs",
    ]
    metadata = variants[[column for column in metadata_columns if column in variants]]
    return metadata.merge(summary, on="variant_id", how="left", validate="one_to_one")


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    variants = load_variants(args.variants)
    records = query_variants(
        variants["opentargets_variant_id"].tolist(),
        args.endpoint,
        args.batch_size,
        args.retries,
    )
    links = flatten_links(variants, records)
    summary = summarize_variants(variants, links)

    links_path = out_dir / "K562_new_FOODIE_finemapped_OpenTargets_E2G_all_links.tsv.gz"
    summary_path = out_dir / "K562_new_FOODIE_finemapped_OpenTargets_E2G_targets.tsv.gz"
    links.to_csv(links_path, sep="\t", index=False, compression="gzip")
    summary.to_csv(summary_path, sep="\t", index=False, compression="gzip")

    run_summary = {
        "input_variants": int(len(variants)),
        "variants_resolved_by_opentargets": int(
            sum(record is not None for record in records.values())
        ),
        "variants_with_e2g_links": int(summary["n_opentargets_target_genes"].gt(0).sum()),
        "total_e2g_rows": int(len(links)),
        "selected_K562_context": int(
            summary["selected_context_class"].eq("K562").sum()
        ),
        "selected_hematopoietic_context": int(
            summary["selected_context_class"].eq("hematopoietic").sum()
        ),
        "selected_other_context": int(
            summary["selected_context_class"].eq("other").sum()
        ),
        "endpoint": args.endpoint,
        "selection_rule": "K562, then hematopoietic, then highest score in any context",
    }
    (out_dir / "run_summary.json").write_text(
        json.dumps(run_summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(run_summary, indent=2))


if __name__ == "__main__":
    main()
