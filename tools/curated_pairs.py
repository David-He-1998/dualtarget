"""Select curated experimental observations for a resolved cancer."""

import csv
import json
from functools import lru_cache

from tools.cancer_resolution.cancer import resolve_cancer


ADVANCED_MODELS = {"in_vivo", "clinical_trial", "approve", "approved"}


def load_curated_pairs(cancer, catalog, data_dir):
    """Read branch-matched evidence from the optional curated table.

    Parameters
    ----------
    cancer : dict
        Resolved cancer from resolve_cancer().
    catalog : dict
        Pinned OncoTree catalog used for cancer resolution.
    data_dir : pathlib.Path
        Screening data directory containing curated_experimental_pairs.csv.

    Returns
    -------
    list of dict
        Example: [{"gene_a": "AR", "gene_b": "BRD4",
        "curated": {"riptac": True, "advanced": True, "matched_nodes": ["PROSTATE"]}}].
    """
    parents = {row["code"]: row.get("parent") for row in catalog["tumor_types"]}

    @lru_cache(maxsize=None)
    def ancestors(code):
        """Return the pinned lineage, including the node itself.

        Parameters
        ----------
        code : str
            OncoTree code from the catalog or TISSUE root.

        Returns
        -------
        set of str
            Example: {"TISSUE", "PROSTATE", "PRAD"}.
        """
        lineage = set()
        while code and code not in lineage:
            lineage.add(code)
            code = parents.get(code)
        return lineage

    @lru_cache(maxsize=None)
    def code_for(label):
        """Resolve a CSV cancer label using the same pinned catalog.

        Parameters
        ----------
        label : str
            A top node or subtype in the curated cancer dictionary.

        Returns
        -------
        str or None
            Example: "PROSTATE" for a resolved prostate label.
        """
        code = label.strip().upper()
        if code == "TISSUE" or code in parents:
            return code
        result = resolve_cancer(label, catalog)
        return result["cancer"]["cancer_id"] if result["status"] == "resolved" else None

    query = cancer["cancer_id"]
    scope = {query, *cancer.get("descendant_codes", ())}
    lineage = ancestors(query)
    path = data_dir / "curated_experimental_pairs.csv"
    if not path.is_file():
        return []
    records = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            models = {model.strip() for model in row["experimental_model"].split(";")}
            advanced = bool(models & ADVANCED_MODELS)
            if not advanced and "in_vitro" not in models:
                continue
            matched = set()
            indications = []
            for label, subtypes in json.loads(row["cancer_type"]).items():
                top = code_for(label)
                if top and top not in lineage | scope:
                    continue
                resolved = {code_for(subtype) for subtype in subtypes} - {None}
                # Refine each branch independently. Unrecognized subtype labels
                # retain their source text and cannot establish a narrower match.
                nodes = ({node for node in resolved if top in ancestors(node)}
                         if top else resolved)
                if advanced and top:
                    hits = {top}
                else:
                    deepest = nodes or ({top} if top and not resolved else set())
                    nonterminal = set().union(*(ancestors(node) - {node} for node in deepest))
                    hits = (deepest - nonterminal) & (scope | lineage if advanced else scope)
                if hits:
                    matched.update(hits)
                    indications.extend(
                        subtype for subtype in subtypes
                        if (advanced and top) or code_for(subtype) in hits or not resolved
                    )
                    if not subtypes:
                        indications.append(label)
            if not matched:
                continue
            records.append({
                "gene_a": row["target_1"].strip(), "gene_b": row["target_2"].strip(),
                "cell_line": row["cell_line"],
                "evidence_type": "direct double perturbation",
                "experiment_id": f"curated:{row['evidence_id']}",
                "references": [{
                    "source_database": "curated_experimental_pairs",
                    "source_record_id": row["evidence_id"],
                    "doi_or_source": row["doi_or_source"], "pmid": row["pmid"],
                }],
                "curated": {
                    **row, "riptac": row["RIPTAC?"] == "Y", "advanced": advanced,
                    "matched_nodes": sorted(matched),
                    "matched_indications": list(dict.fromkeys(indications)),
                },
            })
    return records
