"""Extract assay-defined MSB reference labels and benchmark local spatial retrieval."""

from collections import Counter, defaultdict
from contextlib import closing
import csv
import json
from pathlib import Path
import sqlite3

from openpyxl import load_workbook

from tools.identifiers import resolve_crosswalk_targets
from tools.spatial.localization import assess_spatial_codistribution, load_localization
from tools.spatial.molecular import MolecularEvidence
from tools.spatial_data_preprocess import CROSSWALK, DATABASE, HumanIdentifiers, pair_key

DATA = Path("data")
PREFIX = "msb_e8071"
FILES = {
    "s003": ("Results_hPRS", "Interaction", ("ResultsDirA", "ResultsDirB")),
    "s004": ("Results_hRRS", "Interactions", ("ResultDirA", "ResultDirB")),
    "s005": ("Results_AIRS", "Interaction", ("LuTHy", "BRET", "LuC")),
}
MISSING = {"", "-", "na", "n/a", "nd", "n.d.", "#n/a", "nan", "not determined"}


def present(value):
    """Treat blank and sentinel cells as missing, while retaining numerical zeros.

    Returns
    -------
    bool
        Example: present(0) is True.
    """
    return value is not None and str(value).strip().casefold() not in MISSING


def read_workbooks():
    """Read pair rows and apply the workbook-specific assay rules.

    Returns
    -------
    list of dict
        Example: [{"sheet": "s005", "row": 5, "symbols": ("AIMP2", "KARS"),
        "label": "positive"}].
    """
    observations = []
    for source, (sheet_name, pair_column, assays) in FILES.items():
        path = DATA / "raw" / f"MSB-14-e8071-{source}.xlsx"
        with closing(load_workbook(path, read_only=True, data_only=True)) as workbook:
            rows = workbook[sheet_name].iter_rows(min_row=4, values_only=True)
            header = next(rows)
            assay_columns = [header.index(assay) for assay in assays]
            assert header.index(pair_column) == 0
            for number, row in enumerate(rows, 5):
                if not present(row[0]):
                    continue
                symbols = tuple(part.strip().upper() for part in row[0].split("+"))
                if len(symbols) != 2 or not all(symbols):
                    raise ValueError(f"Invalid pair in {source} row {number}: {row[0]}")
                outcomes = [str(row[index]).strip().casefold() for index in assay_columns]
                before_l = all(map(present, row[:11]))
                # s003/s004 negatives require every cell through direction B.
                complete_negative = (before_l if source == "s005" else
                                     all(map(present, row[:assay_columns[-1] + 1])))
                label = "unlabeled"
                if source != "s004" and before_l and set(outcomes) == {"pos"}:
                    label = "positive"
                elif complete_negative and set(outcomes) == {"neg"}:
                    label = "negative"
                observations.append({"sheet": source, "row": number, "symbols": symbols,
                                     "label": label})
    return observations


def resolve_symbols(observations):
    """Resolve workbook symbols to human UniProt IDs with local crosswalks.

    Returns
    -------
    dict
        Example: {"AKT1": {"uniprot_id": "P31749", "ensembl_id": "ENSG00000142208"}}.
    """
    symbols = sorted({symbol for record in observations for symbol in record["symbols"]})
    crosswalk = DATA / CROSSWALK
    initial = resolve_crosswalk_targets(symbols, crosswalk=crosswalk)
    human = HumanIdentifiers(crosswalk, DATA / "raw" / "hgnc_complete_set.tsv")
    owners = defaultdict(set)
    with crosswalk.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if row.get("uniprot_accession"):
                owners[row["uniprot_accession"]].add(row["ensembl_id"])

    results = {}
    for row in initial:
        symbol = row["query"]
        if row["found"]:
            results[symbol] = row
        elif row.get("ambiguous"):
            results[symbol] = {"issue": "ambiguous", "alternatives": row["alternatives"]}
        else:
            endpoint = human.resolve("msb_e8071", symbol)
            if endpoint:
                genes = owners[endpoint.accession]
                results[symbol] = {"uniprot_id": endpoint.accession,
                                   "ensembl_id": next(iter(genes)) if len(genes) == 1 else None}
            else:
                issue, alternatives = next(
                    (issue, options) for _, original, issue, options in human.issues
                    if original == symbol
                )
                results[symbol] = {"issue": issue, "alternatives": alternatives}
    return results


def merge_pairs(observations, targets):
    """Merge reversed pairs and aliases and preserve conflicting assay labels.

    Returns
    -------
    dict
        Example: {"P31749:Q9Y243": {"label": "conflicting", "observations": [...]}}.
    """
    pairs = defaultdict(list)
    for row in observations:
        a, b = row["symbols"]
        ids = [targets[symbol].get("uniprot_id") for symbol in (a, b)]
        key = pair_key(*ids) if all(ids) else "+".join(sorted((a, b)))
        pairs[key].append(row)
    result = {}
    for key, rows in sorted(pairs.items()):
        labels = {row["label"] for row in rows} - {"unlabeled"}
        label = next(iter(labels)) if len(labels) == 1 else "conflicting" if labels else "unlabeled"
        result[key] = {"label": label, "observations": rows}
    return result


def evaluate(pairs, targets):
    """Score the explicit heteroprotein pair list through the production assessor.

    Returns
    -------
    list of dict
        Example: [{"pair_id": "O60885:P10275", "spatial_score": 7}].
    """
    explicit = [tuple(key.split(":")) for key in pairs if ":" in key]
    explicit = [(a, b) for a, b in explicit if a != b]
    assessor = MolecularEvidence(DATA, set(), set(), explicit)
    for source, status in assessor.statuses.items():
        if status != "ok":
            raise ValueError(f"Spatial input {source} is {status}")
    localization = load_localization(
        {target["ensembl_id"] for target in targets.values() if target.get("ensembl_id")},
        DATA,
    )
    with closing(sqlite3.connect(f"file:{DATA / DATABASE}?mode=ro", uri=True)) as db:
        results = []
        for key, pair in pairs.items():
            rows = pair["observations"]
            symbols = rows[0]["symbols"]
            aliases = sorted({" + ".join(row["symbols"]) for row in rows})
            a, b = (targets[symbol].get("uniprot_id") for symbol in symbols)
            score = best = hpa_status = None
            evidence_ids = []
            matching_study = []
            outside_study = False
            status = "unmapped" if not a or not b else "homomer" if a == b else "assessed"
            if status == "assessed":
                def fallback():
                    """Assess both endpoints using the production HPA fallback."""
                    return assess_spatial_codistribution(
                        *(targets[symbol] for symbol in symbols), DATA, localization=localization,
                    )

                assessment = assessor.score(key, fallback)
                score, hpa = assessment
                best = assessor.summarize(key, assessment)["best_proximity_evidence"]
                hpa_status = hpa["spatial_match"] if hpa is not None else None
                evidence_ids = [identifier for _, _, identifier in assessor.proximity.get(key, ())]
                if evidence_ids:
                    matching_study = [identifier for identifier, publication in db.execute(
                        "SELECT id, publication FROM evidence WHERE pair_id = ?", (key,)
                    ) if identifier in evidence_ids and any(token in (publication or "").lower()
                        for token in ("10.15252/msb.20178071", "pubmed:29997244"))]
                outside_study = bool(set(evidence_ids) - set(matching_study)
                                     or key in assessor.neighborhood)
            results.append({
                "pair_id": key if a and b else "", "gene_a": symbols[0], "gene_b": symbols[1],
                "uniprot_a": a, "uniprot_b": b, "reference_label": pair["label"],
                "source_rows": ";".join(f'{row["sheet"]}:{row["row"]}:{row["label"]}' for row in rows),
                "original_pairs": ";".join(aliases), "assessment_status": status,
                "spatial_score": score, "molecular_hit": key in assessor.best,
                "best_proximity_evidence": best, "hpa_fallback_status": hpa_status,
                "evidence_ids": ";".join(evidence_ids),
                "benchmark_study_evidence_ids": ";".join(matching_study),
                "molecular_hit_excluding_benchmark_study": outside_study,
            })
    return results


def write_csv(path, rows):
    """Write a row-preserving CSV with stable headers.

    Examples
    --------
    A file starts with pair_id,gene_a,gene_b.
    """
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    """Publish extracted labels and complete scored candidate data.

    Examples
    --------
    Example counts: {"positive": {"pairs": 25, "molecular_hits": 10}}.
    """
    observations = read_workbooks()
    targets = resolve_symbols(observations)
    pairs = merge_pairs(observations, targets)
    results = evaluate(pairs, targets)
    reference = [row for row in results if row["reference_label"] != "unlabeled"]
    reference_columns = ("pair_id", "gene_a", "gene_b", "uniprot_a", "uniprot_b",
                         "reference_label", "source_rows", "original_pairs")
    write_csv(DATA / f"{PREFIX}_reference_pairs.csv",
              [{field: row[field] for field in reference_columns} for row in reference])
    write_csv(DATA / f"{PREFIX}_proximity_results.csv", results)
    summary = {
        "workbook_labels": {
            source: dict(Counter(row["label"] for row in observations if row["sheet"] == source))
            for source in FILES
        },
        "source_pair_rows": len(observations), "unique_candidate_pairs": len(results),
        "identifier_issues": {symbol: row for symbol, row in targets.items() if "issue" in row},
        "classes": {},
    }
    for label in ("positive", "negative", "conflicting", "unlabeled"):
        group = [row for row in results if row["reference_label"] == label]
        assessed = [row for row in group if row["assessment_status"] == "assessed"]
        summary["classes"][label] = {
            "pairs": len(group), "assessed": len(assessed),
            "assessment_status": dict(Counter(row["assessment_status"] for row in group)),
            "molecular_hits": sum(row["molecular_hit"] for row in assessed),
            "molecular_hits_excluding_benchmark_study": sum(
                row["molecular_hit_excluding_benchmark_study"] for row in assessed),
            "hpa_fallback_hits": sum(row["best_proximity_evidence"] == "HPA" for row in assessed),
            "score_distribution": dict(Counter(row["spatial_score"] for row in assessed)),
            "with_benchmark_study_evidence": sum(bool(row["benchmark_study_evidence_ids"])
                                                 for row in assessed),
        }
    (DATA / f"{PREFIX}_proximity_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8",
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
