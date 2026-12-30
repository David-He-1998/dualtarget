"""Assess local molecular proximity and use HPA overlap as a fallback."""

from collections import defaultdict
from contextlib import closing
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
import sqlite3

from tools.spatial.localization import assess_spatial_codistribution, load_localization
from tools.spatial_data_preprocess import (
    DATABASE, DEFAULT_MODERATE_SIMILARITY, DEFAULT_SHARED_BAITS,
    DEFAULT_STRONG_SIMILARITY, SOURCES, VERSION, bioid_fingerprints,
    pair_key,
)

PROXIMITY_SCORES = {
    "xlms_baseline": 10, "fret_bret_baseline": 10,
    "direct_bioid": 8, "xlms_context_uncertain": 8, "direct_binding": 7,
    "y2h": 6, "shared_bioid_strong": 6, "affinity": 5,
    "shared_bioid_moderate": 4,
}
SUPPORT_KINDS = {
    "direct_bioid_supported": ({"direct_bioid"}, {"human_cell_map", "intact"}),
    "xlms_supported": ({"xlms_baseline", "xlms_context_uncertain"}, {"xlinkdb"}),
    "fret_bret_supported": ({"fret_bret_baseline"}, {"intact"}),
    "direct_binding_supported": ({"direct_binding"}, {"intact"}),
    "y2h_supported": ({"y2h"}, {"intact"}),
    "affinity_supported": ({"affinity"}, {"intact"}),
}


@dataclass(frozen=True)
class SpatialSettings:
    """Runtime thresholds and score weights."""

    scores: dict = field(default_factory=PROXIMITY_SCORES.copy)
    hpa_baseline: int = 1
    minimum_shared_baits: int = DEFAULT_SHARED_BAITS
    moderate_similarity: float = DEFAULT_MODERATE_SIMILARITY
    strong_similarity: float = DEFAULT_STRONG_SIMILARITY


def evidence_revision(data_dir):
    """Return the local database revision for invalidating finder caches.

    Returns
    -------
    tuple or None
        Example: (1798570000000000000, 365027328).
    """
    try:
        stat = (Path(data_dir) / DATABASE).stat()
    except OSError:
        return None
    return stat.st_mtime_ns, stat.st_size


@lru_cache(maxsize=2)
def source_index(path, revision):
    """Load reusable source coverage and BioID fingerprints for one revision.

    Returns
    -------
    tuple
        Example: ({"intact": "ok"}, {"intact": {"P10275"}}, ({}, sparse_matrix)).
    """
    with closing(sqlite3.connect(f"{path.as_uri()}?mode=ro", uri=True)) as db:
        if db.execute("PRAGMA user_version").fetchone()[0] != VERSION:
            raise ValueError("Unsupported spatial evidence index version")
        sources = tuple(SOURCES)
        parameters = ",".join("?" for _ in sources)
        statuses = dict(db.execute(
            f"SELECT name, status FROM source WHERE name IN ({parameters})", sources,
        ))
        coverage = defaultdict(set)
        for source, protein in db.execute(
            f"SELECT source, protein FROM coverage WHERE source IN ({parameters})", sources,
        ):
            coverage[source].add(protein)
        fingerprints = bioid_fingerprints(db)
    return statuses, coverage, fingerprints


def neighborhood_matches(anchors, effectors, fingerprints, settings):
    """Find qualifying shared BioID neighborhoods for candidate role pools.

    Parameters
    ----------
    anchors, effectors : set of str
        Role-specific accessions from candidate generation.
    fingerprints : tuple
        Row index and normalized sparse matrix from bioid_fingerprints().
    settings : SpatialSettings
        Shared-bait and cosine similarity thresholds.

    Returns
    -------
    dict
        Example: {"P12345:Q67890": ("shared_bioid_strong", 3, 0.91)}.
    """
    prey, matrix = fingerprints
    targets = sorted(effectors & prey.keys())
    target_matrix = matrix[[prey[accession] for accession in targets]]
    presence = target_matrix.copy()
    presence.data[:] = 1
    matches = {}
    for anchor in sorted(anchors & prey.keys()):
        row = matrix[prey[anchor]]
        similarity = (target_matrix @ row.T).tocoo()
        binary = row.copy()
        binary.data[:] = 1
        counts = (presence @ binary.T).tocoo()
        shared = dict(zip(counts.row, counts.data))
        for index, value in zip(similarity.row, similarity.data):
            if (anchor != targets[index] and value >= settings.moderate_similarity
                    and shared[index] >= settings.minimum_shared_baits):
                kind = ("shared_bioid_strong" if value >= settings.strong_similarity
                        else "shared_bioid_moderate")
                matches[pair_key(anchor, targets[index])] = (
                    kind, int(shared[index]), min(1.0, float(value)),
                )
    return matches


class MolecularEvidence:
    """Load indexed candidate evidence and provide spatial ranking and details."""

    def __init__(self, data_dir, anchors, effectors, reserved=(), settings=None):
        """Read matching observations and prepare sparse neighborhood matches.

        Parameters
        ----------
        data_dir : path-like
            Preprocessing directory containing the local SQLite index.
        anchors, effectors : set of str
            Protein accessions from the regular role pools.
        reserved : iterable of tuple
            Additional curated orientation accessions from curated_orientations().
        settings : SpatialSettings or None
            Optional score and threshold overrides.

        Examples
        --------
        A missing index yields an assessor with source statuses set to missing.
        """
        self.settings = settings or SpatialSettings()
        self.proximity = defaultdict(list)
        self.coverage = {}
        self.statuses = dict.fromkeys(SOURCES, "missing_index")
        self.neighborhood = {}
        self.best = {}
        self.prey = {}
        self.matrix = None
        path = (Path(data_dir) / DATABASE).resolve()
        revision = evidence_revision(data_dir)
        if revision is None:
            return
        reserved = tuple(reserved)
        extra = {pair_key(a, b) for a, b in reserved}
        try:
            self.statuses, self.coverage, fingerprints = source_index(path, revision)
            self.prey, self.matrix = fingerprints
            groups = tuple(self.settings.scores)
            kind_parameters = ",".join("?" for _ in groups)
            source_parameters = ",".join("?" for _ in SOURCES)
            query = (
                "SELECT pair_id, source, kind, id, protein_a, protein_b FROM evidence "
                f"WHERE source IN ({source_parameters}) AND kind IN ({kind_parameters})"
            )
            with closing(sqlite3.connect(f"{path.as_uri()}?mode=ro", uri=True)) as db:
                for key, source, kind, identifier, a, b in db.execute(query, (*SOURCES, *groups)):
                    if key not in extra and not (
                        a in anchors and b in effectors or b in anchors and a in effectors
                    ):
                        continue
                    self.proximity[key].append((kind, source, identifier))
            self.neighborhood = neighborhood_matches(
                anchors, effectors, fingerprints, self.settings,
            )
            for a, b in reserved:
                self.neighborhood.update(neighborhood_matches({a}, {b}, fingerprints,
                                                              self.settings))
        except (OSError, ValueError, sqlite3.Error):
            self.proximity.clear()
            self.neighborhood.clear()
            self.prey = {}
            self.matrix = None
            self.statuses = dict.fromkeys(SOURCES, "processing_failure")
        for key in self.proximity.keys() | self.neighborhood.keys():
            kinds = {kind for kind, _, _ in self.proximity.get(key, ())}
            if key in self.neighborhood:
                kinds.add(self.neighborhood[key][0])
            self.best[key] = min(kinds, key=lambda kind: (-self.settings.scores[kind], kind))

    def score(self, key, assess_hpa):
        """Score molecular evidence first and lazily fall back to HPA.

        Returns
        -------
        tuple
            Example: (7, None), where the last value is the HPA assessment.
        """
        hpa = None
        best = self.best.get(key)
        if best:
            proximity = self.settings.scores[best]
        else:
            hpa = assess_hpa()
            proximity = self.settings.hpa_baseline if hpa["spatial_score"] in (1, 2) else 0
        return min(10, max(0, proximity)), hpa

    def summarize(self, key, assessed):
        """Attach evidence identifiers and source coverage to a shortlisted pair.

        Returns
        -------
        dict
            Example fields: {"riptac_spatial_score": 7, "molecular_proximity_score": 7}.
        """
        score, hpa = assessed
        records = self.proximity.get(key, ())
        a, b = key.split(":")
        kinds = {kind for kind, _, _ in records}
        retrieved = {source for _, source, _ in records}
        neighborhood = self.neighborhood.get(key)
        if neighborhood:
            retrieved.add("human_cell_map")
        result = {
            "riptac_spatial_score": score, "molecular_proximity_score": score,
            "best_proximity_evidence": self.best.get(key) or ("HPA" if score else None),
            "proximity_evidence_ids": [identifier for _, _, identifier in records],
            "spatial_source_status": {},
        }
        for source in SOURCES:
            status = self.statuses.get(source, "processing_failure")
            coverage = self.coverage.get(source, ())
            if status == "ok":
                if source in retrieved:
                    status = "positive_evidence_retrieved"
                elif a in coverage and b in coverage:
                    status = "no_evidence_retrieved"
                else:
                    status = "protein_not_covered"
            result["spatial_source_status"][source] = status
        for field, (eligible, sources) in SUPPORT_KINDS.items():
            searched = any(result["spatial_source_status"][source]
                           in {"positive_evidence_retrieved", "no_evidence_retrieved"}
                           for source in sources)
            result[field] = bool(kinds & eligible) if searched else None
        shared_count = similarity = None
        if a in self.prey and b in self.prey:
            overlap = self.matrix[self.prey[a]].multiply(self.matrix[self.prey[b]])
            shared_count, similarity = overlap.nnz, min(1.0, float(overlap.sum()))
        result.update(shared_bioid_supported=bool(neighborhood) if shared_count is not None else None,
                      shared_bait_count=shared_count, neighborhood_similarity=similarity)
        if hpa is not None:
            result["hpa_fallback"] = hpa
        return result


def assess_shortlisted_sl_pairs(pairs, data_dir):
    """Annotate eligible SL reports using the same assessor as RIPTAC discovery.

    Parameters
    ----------
    pairs : list of dict
        Eligible shortlisted records from screen_sl_safety().
    data_dir : path-like
        Local molecular index and optional HPA localization table.

    Returns
    -------
    list of dict
        Annotated copies in the same order, for example
        [{"pair_id": "O60885:P10275", "riptac_spatial_score": 7}].
    """
    if not pairs:
        return []

    # Limit the search to the exact shortlisted pairs. An SL shortlist has no
    # independent anchor and effector pools to combine.
    endpoints = {
        pair["pair_id"]: (pair["target_a"], pair["target_b"]) for pair in pairs
    }
    explicit_pairs = [
        (first["uniprot_id"], second["uniprot_id"])
        for first, second in endpoints.values()
    ]
    molecular = MolecularEvidence(data_dir, set(), set(), explicit_pairs)

    # Older SL-only data bundles may not include HPA localization.
    genes = {
        (target.get("ensembl_id") or "").partition(".")[0]
        for key, targets in endpoints.items() if key not in molecular.best
        for target in targets
    }
    try:
        localization = load_localization(genes, data_dir)
    except (OSError, ValueError):
        localization = {}

    assessments = {}
    for key, (first, second) in endpoints.items():
        assessed = molecular.score(
            key, lambda: assess_spatial_codistribution(
                first, second, data_dir, localization=localization,
            ),
        )
        assessments[key] = molecular.summarize(key, assessed)
    return [{**pair, **assessments[pair["pair_id"]]} for pair in pairs]
