"""Build the offline molecular evidence index from local human datasets."""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from dataclasses import dataclass, field
import hashlib
import io
import json
from pathlib import Path
import re
import sqlite3
import tempfile
from zipfile import BadZipFile, ZipFile
import zlib

from tools.identifiers import resolve_crosswalk_targets, split_uniprot
from tools.spatial.localization import assess_spatial_codistribution, load_localization

DATABASE = "spatial_evidence.sqlite"
AUDIT = "spatial_preprocessing_audit.json"
CROSSWALK = "gene_crosswalk_gencode_v23.jsonl"
DEFAULT_BFDR = 0.01
DEFAULT_SHARED_BAITS = 2
DEFAULT_MODERATE_SIMILARITY = 0.70
DEFAULT_STRONG_SIMILARITY = 0.85
VERSION = 1
MI = re.compile(r"MI:\d{4}")
HUMAN = re.compile(r"(?:^|\|)taxid:9606(?=\(|\||$)")
RECRUITMENT = re.compile(
    r"\b(?:riptac|protac|molecular glue|rapamycin|rapalog|"
    r"(?:chemically|compound)[ -]induced (?:dimerization|proximity|recruitment))\b",
    re.I,
)
SOURCES = {
    "human_cell_map": (
        "Go et al. (2021)", "https://cell-map.org/explore/reports/",
        ("Human_cell_map_bait.txt", "Human_cell_map_prey.txt",
         "Human_cell_map_prey-bait.txt"),
    ),
    "xlinkdb": (
        "6.0", "https://xlinkdb.gs.washington.edu/",
        ("xlinkdb-output.txt",),
    ),
    "intact": (
        None, "https://www.ebi.ac.uk/intact/downloads",
        ("IntAct_human.zip", "psi-mi.obo"),
    ),
    "signor": (
        None, "https://signor.uniroma2.it/downloads.php",
        ("SIGNOR_human_all.tsv",),
    ),
}

SCHEMA = """
CREATE TABLE source (
    name TEXT PRIMARY KEY, status TEXT NOT NULL, provenance TEXT NOT NULL
);
CREATE TABLE evidence (
    id TEXT PRIMARY KEY, pair_id TEXT NOT NULL, source TEXT NOT NULL,
    kind TEXT NOT NULL, protein_a TEXT NOT NULL, protein_b TEXT NOT NULL,
    isoform_a TEXT, isoform_b TEXT, original_a TEXT NOT NULL,
    original_b TEXT NOT NULL, publication TEXT, method TEXT NOT NULL,
    original_id TEXT, condition TEXT, details BLOB NOT NULL
);
CREATE TABLE coverage (
    source TEXT NOT NULL, protein TEXT NOT NULL, PRIMARY KEY (source, protein)
) WITHOUT ROWID;
CREATE TABLE bioid (
    bait TEXT NOT NULL, prey TEXT NOT NULL, bfdr REAL NOT NULL,
    PRIMARY KEY (bait, prey)
) WITHOUT ROWID;
CREATE TABLE identifier_issue (
    source TEXT NOT NULL, identifier TEXT NOT NULL, status TEXT NOT NULL,
    alternatives TEXT NOT NULL, occurrences INTEGER NOT NULL,
    PRIMARY KEY (source, identifier, status, alternatives)
) WITHOUT ROWID;
"""


@dataclass(frozen=True)
class Endpoint:
    """Normalized endpoint with the study's original identifier."""

    accession: str
    original: str
    isoform: str | None = None


@dataclass(frozen=True)
class Observation:
    """Indexed evidence with source order, provenance and method details."""

    kind: str
    first: Endpoint
    second: Endpoint
    method: str
    original_id: str | None = None
    publication: str | None = None
    condition: str | None = None
    details: dict = field(default_factory=dict)
    identity: tuple | None = None


def pair_key(first, second):
    """Build an unordered pair key from two normalized accessions.

    Returns
    -------
    str
        Example: "O60885:P10275".
    """
    return ":".join(sorted((first, second)))


def keep_fields(row, names):
    """Select populated fields from a parsed source row.

    Returns
    -------
    dict
        Example: {"PMID": "34079125"}.
    """
    return {name: row[name] for name in names if row.get(name) not in (None, "", "-")}


def identifier_key(value):
    """Normalize case and strip Ensembl/RefSeq versions for crosswalk matching.

    Returns
    -------
    str
        Example: "ENSG00000169083".
    """
    return re.sub(r"^((?:ENS[GPT]\d+|[NX][MP]_\d+))\.\d+$", r"\1",
                  value.strip().upper())


class HumanIdentifiers:
    """Resolve explicit source accessions and local human identifier aliases."""

    def __init__(self, crosswalk, hgnc=None):
        """Load identifiers from the generated crosswalk and optional HGNC TSV.

        Parameters
        ----------
        crosswalk : Path
            Generated gene_crosswalk_gencode_v23.jsonl.
        hgnc : Path or None
            Local HGNC complete-set download, used for RefSeq and prior symbols.

        Examples
        --------
        >>> HumanIdentifiers.__name__
        'HumanIdentifiers'
        """
        self.approved = defaultdict(set)
        self.aliases = defaultdict(set)
        self.issues = Counter()

        # Prefer approved symbols and preserve every candidate on alias collisions.
        with crosswalk.open(encoding="utf-8") as stream:
            for line in stream:
                row = json.loads(line)
                accessions = row.get("uniprot_accession_candidates") or (
                    row.get("uniprot_accession"),
                )
                self.add(self.approved, row.get("approved_gene_symbol"), accessions)
                for alias in (row.get("ensembl_id"), row.get("hgnc_id"),
                              row.get("hgnc_entrez_id"), *(row.get("aliases") or ())):
                    self.add(self.aliases, alias, accessions)

        # The pinned HGNC table supplies RefSeq aliases omitted by the crosswalk.
        if hgnc is not None and hgnc.is_file():
            with hgnc.open(encoding="utf-8", newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    accessions = row["uniprot_ids"].split("|")
                    self.add(self.approved, row["symbol"], accessions)
                    for field_name in ("refseq_accession", "prev_symbol", "alias_symbol"):
                        for alias in row[field_name].split("|"):
                            self.add(self.aliases, alias, accessions)

    @staticmethod
    def add(index, value, accessions):
        """Add trusted accession candidates for one local identifier.

        Examples
        --------
        >>> index = defaultdict(set)
        >>> HumanIdentifiers.add(index, "AR", ["P10275"])
        >>> dict(index)
        {'AR': {'P10275'}}
        """
        if value:
            for accession in accessions:
                parsed = split_uniprot(accession or "")
                if parsed:
                    index[identifier_key(value)].add(parsed[0])

    def resolve(self, source, original, *, declared=(), source_mapping=None):
        """Resolve one endpoint and log unresolved or ambiguous assignments.

        Parameters
        ----------
        source, original : str
            Dataset name and original identifier.
        declared : iterable of str
            Explicit UniProt assignment(s) from the source endpoint.
        source_mapping : iterable of str or None
            Cross-references from a source metadata table, when available.

        Returns
        -------
        Endpoint or None
            Example: Endpoint("P10275", "P10275-2", "P10275-2").
        """
        # Explicit source identifiers outrank aliases but cannot resolve an
        # ambiguous protein assignment without additional evidence.
        candidates = {p for value in declared if (p := split_uniprot(value))}
        if source_mapping and not candidates:
            candidates = {(value, None) for value in source_mapping}
        if not candidates:
            key = identifier_key(original)
            aliases = self.approved.get(key) or self.aliases.get(key, ())
            candidates = {(value, None) for value in aliases}
        if len(candidates) == 1:
            accession, isoform = next(iter(candidates))
            return Endpoint(accession, original, isoform)
        alternatives = tuple(sorted(isoform or accession for accession, isoform in candidates))
        status = "ambiguous" if alternatives else "unresolved"
        self.issues[source, original, status, alternatives] += 1
        return None


@contextmanager
def tsv(path, required):
    """Open a tab-separated source and reject incompatible headers.

    Yields
    ------
    csv.DictReader
        Example row: {"Bait": "AARS2", "BFDR": "0.00"}.
    """
    with path.open(encoding="utf-8-sig", newline="") as stream:
        records = csv.DictReader(stream, delimiter="\t")
        missing = set(required) - set(records.fieldnames or ())
        if missing:
            raise ValueError(f"{path.name} is missing columns {sorted(missing)}")
        yield records


def cell_map(raw, identifiers, coverage, counters, *, bfdr):
    """Stream Human Cell Map BioID records using the local bait/prey annotations.

    Parameters
    ----------
    raw : Path
        Directory containing the three Human Cell Map exports.
    identifiers : HumanIdentifiers
        Shared local identifier index.
    coverage : set
        Source coverage output, including annotated baits and prey.
    counters : Counter
        Source parsing audit counts.
    bfdr : float
        Inclusive significance threshold.

    Yields
    ------
    Observation
        Example: Observation("direct_bioid", Endpoint("Q5JTZ9", "AARS2"),
        Endpoint("P24752", "NP_000010.1"), "BioID").
    """
    metadata = [defaultdict(set), defaultdict(set)]
    for mapping, filename, key in zip(
        metadata, SOURCES["human_cell_map"][2], ("bait", "RefSeq")
    ):
        with tsv(raw / filename, (key, "symbol", "UniProt")) as rows:
            for row in rows:
                accessions = re.split(r"[|;, ]+", row["UniProt"])
                protein = identifiers.resolve("human_cell_map", row["symbol"],
                                              declared=accessions)
                if protein:
                    coverage.add(protein.accession)
                    mapping[identifier_key(row[key])].add(protein.accession)
                    if key == "RefSeq":
                        mapping[identifier_key(row["symbol"])].add(protein.accession)

    # The prey-bait export labels RefSeq values as UniProtID. Its mapped RefSeq
    # takes precedence over the gene-symbol fallback.
    bait_map, prey_map = metadata
    fields = ("Bait", "Prey", "PreyGene", "BFDR")
    with tsv(raw / SOURCES["human_cell_map"][2][2], fields) as rows:
        for row in rows:
            counters["input_rows"] += 1
            try:
                confidence = float(row["BFDR"])
            except (TypeError, ValueError):
                counters["invalid_bfdr"] += 1
                continue
            if not 0 <= confidence <= bfdr:
                continue
            bait = identifiers.resolve("human_cell_map", row["Bait"],
                                       source_mapping=bait_map.get(identifier_key(row["Bait"])))
            prey = identifiers.resolve(
                "human_cell_map", row["Prey"],
                declared=(row.get("UniProtID") or "",),
                source_mapping=(prey_map.get(identifier_key(row["Prey"]))
                                or prey_map.get(identifier_key(row["PreyGene"]))
                                or identifiers.approved.get(identifier_key(row["PreyGene"]))
                                or identifiers.aliases.get(identifier_key(row["PreyGene"]))),
            )
            if bait and prey:
                # Self label rows can inform the fingerprint's bait frequency.
                details = keep_fields(row, ("PreyGene", "AvgSpec", "FoldChange",
                                            "SaintScore", "PreySequenceLength"))
                details.update(bfdr=confidence, cell_line="HEK293")
                yield Observation("direct_bioid", bait, prey, "BioID",
                                  f'{row["Bait"]}>{row["Prey"]}', "34079125",
                                  "cellular", details)


def xlinkdb(raw, identifiers, coverage, counters):
    """Read experimental XLinkDB residue pairs from the human inter export.

    Yields
    ------
    Observation
        Example: Observation("xlms_context_uncertain", Endpoint("O95168", "O95168"),
        Endpoint("A0A096LP55", "A0A096LP55"), "XL-MS").
    """
    source = "xlinkdb"
    fields = ("accessionA", "accessionB", "pepA", "pepB", "modposA", "modposB",
              "Datasets(s)")
    with tsv(raw / SOURCES[source][2][0], fields) as rows:
        for row in rows:
            counters["input_rows"] += 1
            # Require original experimental dataset attribution and residue data.
            datasets = tuple(sorted({entry.strip() for entry in
                                     (row["Datasets(s)"] or "").split(",")
                                     if entry.strip() not in {"", "-", "N/A"}}))
            if not datasets or any(not row.get(name) for name in fields[:-1]):
                continue
            if not all(re.fullmatch(r"[1-9]\d*", row[f"modpos{side}"]) for side in "AB"):
                counters["ambiguous_residue_assignments"] += 1
                continue
            names = [row.get(f"uniprot{side}") or "" for side in "AB"]
            if any("_" in name and not name.endswith("_HUMAN") for name in names):
                counters["nonhuman_entry_names"] += 1
                continue
            endpoints = []
            for side in "AB":
                original = row[f"accession{side}"]
                declared = re.split(r"[|;,/ ]+", original)
                endpoint = identifiers.resolve(source, original, declared=declared)
                endpoints.append(endpoint)
            first, second = endpoints
            coverage.update(endpoint.accession for endpoint in endpoints if endpoint)
            if not first or not second or first.accession == second.accession:
                continue

            # Site scores describe compatibility with structures/models, not
            # experimental identification confidence. This export has neither
            # validated baseline metadata nor identification confidence per row.
            induced = tuple(dataset for dataset in datasets
                            if RECRUITMENT.search(dataset.replace("_", " ")))
            details = keep_fields(row, (
                "pepA", "pepB", "kposA", "kposB", "pepA_id", "pepB_id",
                "startPosA", "startPosB", "uniprotA", "uniprotB",
                "AvailableModels", "ModelSiteConfidenceScores",
                "AvailableStructures", "StructureSiteConfidenceScores",
            ))
            details.update(residue_a=int(row["modposA"]), residue_b=int(row["modposB"]),
                           datasets=datasets, induced_datasets=induced,
                           identification_confidence=None)
            ends = tuple(sorted((hit.isoform or hit.accession, int(row[f"modpos{side}"]),
                                 row[f"pep{side}"])
                                for hit, side in zip(endpoints, "AB")))
            original_id = "|".join(str(row.get(f"pep{side}_id") or row[f"pep{side}"])
                                   for side in "AB")
            kind = "xlms_induced" if induced == datasets else "xlms_context_uncertain"
            yield Observation(kind, first, second, "XL-MS", original_id,
                              condition="induced" if kind == "xlms_induced" else "uncertain",
                              details=details, identity=(ends, datasets))


def psi_mi(path):
    """Read PSI-MI terms and build the non-obsolete parent-child graph.

    Returns
    -------
    tuple
        Example: ({"MI:0012": "bioluminescence resonance energy transfer"},
        {"MI:0055": {"MI:0012"}}).
    """
    names = {}
    children = defaultdict(set)
    for stanza in path.read_text(encoding="utf-8").split("[Term]")[1:]:
        fields = defaultdict(list)
        for line in stanza.splitlines():
            key, separator, value = line.partition(": ")
            if separator:
                fields[key].append(value)
        if not fields["id"] or fields["is_obsolete"] == ["true"]:
            continue
        code = fields["id"][0]
        names[code] = fields["name"][0]
        for parent in fields["is_a"]:
            children[parent.split()[0]].add(code)
    return names, children


def method_family(root, children):
    """Collect a PSI-MI root and its transitive descendants.

    Returns
    -------
    set
        Example: {"MI:0055", "MI:0012"}.
    """
    found = set()
    pending = [root]
    while pending:
        code = pending.pop()
        if code not in found:
            found.add(code)
            pending.extend(children.get(code, ()))
    return found


def intact_categories(method, interaction, context, families):
    """Classify the strongest justified IntAct category and flag causal evidence.

    Parameters
    ----------
    method, interaction : str
        Raw PSI-MITAB detection and interaction type annotations.
    context : str
        Source host, interaction annotations and experimental parameters.
    families : dict
        Ontology term sets built by method_family().

    Returns
    -------
    tuple
        Example: ("y2h", False).
    """
    methods = set(MI.findall(method))
    types = set(MI.findall(interaction))
    if not methods & families["experimental"] or types & families["genetic"]:
        return None, False
    causal = bool(types & families["causal"])
    if RECRUITMENT.search(context):
        return "intact_induced", causal
    # Two hybrid is scored for binding capability even when the interaction
    # type is direct. Reserve baseline FRET/BRET for explicit cellular context.
    if methods & families["bioid"]:
        return "direct_bioid", causal
    if methods & families["fret"]:
        cellular = re.search(
            r"\b(?:live cells?|intact cells?|in-cell|in cells?|cell-based)\b", context, re.I
        )
        baseline = re.search(
            r"\b(?:untreated|vehicle|basal|constitutive|baseline|no ligand)\b", context, re.I
        )
        if cellular and baseline:
            return "fret_bret_baseline", causal
        return "fret_bret_context_uncertain", causal
    if methods & families["y2h"]:
        return "y2h", causal
    if methods & families["spr"] or types & families["direct"]:
        return "direct_binding", causal
    if methods & families["affinity"] or types & families["physical"]:
        return "affinity", causal
    return None, causal


def intact(raw, identifiers, coverage, counters):
    """Stream relevant positive human protein observations from IntAct MITAB.

    Yields
    ------
    Observation
        Example: Observation("y2h", Endpoint("P10275", "uniprotkb:P10275"),
        Endpoint("O60885", "uniprotkb:O60885"), "MI:0018").
    """
    source = "intact"
    archive, ontology = (raw / name for name in SOURCES[source][2])
    names, children = psi_mi(ontology)
    roots = {
        "experimental": "MI:0045", "protein": "MI:0326", "genetic": "MI:0208",
        "fret": "MI:0055", "bret": "MI:0012", "y2h": "MI:0018",
        "bioid": "MI:1314", "spr": "MI:0107", "direct": "MI:0407",
        "physical": "MI:0915", "affinity": "MI:0004", "pulldown": "MI:0096",
        "causal": "MI:2233",
    }
    if missing := set(roots.values()) - names.keys():
        raise ValueError(f"Missing verified PSI-MI terms: {sorted(missing)}")
    families = {group: method_family(root, children) for group, root in roots.items()}
    families["fret"].update(families["bret"])
    families["affinity"].update(families["pulldown"])
    columns = (
        "#ID(s) interactor A", "ID(s) interactor B", "Taxid interactor A",
        "Taxid interactor B", "Type(s) interactor A", "Type(s) interactor B",
        "Negative", "Expansion method(s)", "Interaction detection method(s)",
        "Interaction type(s)", "Publication Identifier(s)", "Interaction identifier(s)",
        "Confidence value(s)", "Host organism(s)", "Interaction annotation(s)",
        "Interaction parameter(s)", "Experimental role(s) interactor A",
        "Experimental role(s) interactor B", "Biological role(s) interactor A",
        "Biological role(s) interactor B", "Feature(s) interactor A",
        "Feature(s) interactor B", "Interaction Xref(s)", "Update date",
    )
    with ZipFile(archive) as zipped, zipped.open("human.txt") as member:
        counters["snapshot_member_date"] = "-".join(
            str(part).zfill(2) for part in zipped.getinfo("human.txt").date_time[:3]
        )
        with io.TextIOWrapper(member, encoding="utf-8-sig") as stream:
            header = stream.readline().rstrip("\r\n").split("\t")
            offsets = [header.index(column) for column in columns]
            required = max(offsets)
            for line in stream:
                counters["input_rows"] += 1
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) <= required:
                    counters["malformed_rows"] += 1
                    continue
                original_a, original_b, tax_a, tax_b, type_a, type_b, negative, expansion = (
                    fields[index] for index in offsets[:8]
                )
                if (negative.lower() not in {"false", "-", ""} or expansion not in {"-", ""}
                        or not HUMAN.search(tax_a) or not HUMAN.search(tax_b)
                        or not (set(MI.findall(type_a)) & families["protein"]
                                and set(MI.findall(type_b)) & families["protein"])):
                    continue
                first, second = [
                    identifiers.resolve(
                        source, value, declared=(token for token in value.split("|")
                                                 if token.startswith("uniprotkb:")),
                        source_mapping=identifiers.aliases.get(
                            identifier_key(value.partition(":")[2])
                        ) if value.startswith(("ensembl:", "refseq:", "hgnc:")) else None,
                    )
                    for value in (original_a, original_b)
                ]
                coverage.update(endpoint.accession for endpoint in (first, second) if endpoint)
                if not first or not second or first.accession == second.accession:
                    continue

                row = {name: fields[index] for name, index in zip(columns[8:], offsets[8:])}
                method, interaction, pubs, ids, confidence, host, annotations, parameters = (
                    row[name] for name in columns[8:16]
                )
                context = " ".join((host, annotations, parameters))
                kind, causal = intact_categories(method, interaction, context, families)
                if kind is None and not causal:
                    continue
                # The indexed columns already retain method, citations and IDs.
                # Skip participant feature and cross-reference lists that are
                # unrelated to experimental conditions or assay quality.
                details = keep_fields(row, (*columns[8:10], *columns[12:20], "Update date"))
                details.update(causal_annotation=causal, taxa=(tax_a, tax_b))
                original_id = "|".join(sorted(ids.split("|"))) if ids not in {"", "-"} else None
                publication = "|".join(sorted(pubs.split("|"))) if pubs not in {"", "-"} else None
                # Preserve orientation for labeled bait/prey and causal records.
                direction = (
                    (first.original, second.original, row[columns[16]], row[columns[17]])
                    if kind == "direct_bioid" or causal
                    else tuple(sorted((first.original, second.original)))
                )
                identity = (original_id, direction, interaction, confidence, host,
                            annotations, parameters)
                yield Observation(kind or "causal_annotation", first, second,
                                  "|".join(sorted(set(MI.findall(method)))), original_id,
                                  publication, "induced" if kind == "intact_induced" else None,
                                  details, identity)


def signor(raw, identifiers, coverage, counters):
    """Read directed human protein-protein causal annotations from SIGNOR.

    Yields
    ------
    Observation
        Example: Observation("causal_annotation", Endpoint("P10275", "P10275"),
        Endpoint("O60885", "O60885"), "binding", "SIGNOR-123").
    """
    source = "signor"
    fields = ("IDA", "IDB", "TYPEA", "TYPEB", "EFFECT", "MECHANISM", "DIRECT",
              "PMID", "SIGNOR_ID", "TAX_ID", "CELL_DATA", "TISSUE_DATA")
    with tsv(raw / SOURCES[source][2][0], (*fields, "DATABASEA", "DATABASEB")) as rows:
        for row in rows:
            counters["input_rows"] += 1
            if (row["TYPEA"], row["TYPEB"]) != ("protein", "protein"):
                continue
            # SIGNOR's human entity export includes studies in other species.
            # Retain the experimental taxon so downstream comparisons can gate it.
            first, second = [
                identifiers.resolve(source, row[f"ID{side}"],
                                    declared=(row[f"ID{side}"],)
                                    if row[f"DATABASE{side}"].upper() == "UNIPROT" else ())
                for side in "AB"
            ]
            coverage.update(endpoint.accession for endpoint in (first, second) if endpoint)
            if not first or not second or first.accession == second.accession:
                continue
            details = keep_fields(row, (*fields, "DATABASEA", "DATABASEB", "ENTITYA",
                                        "ENTITYB", "RESIDUE", "SEQUENCE", "SCORE", "NOTES",
                                        "SENTENCE", "MODULATOR_COMPLEX", "TARGET_COMPLEX"))
            yield Observation("causal_annotation", first, second, row["MECHANISM"] or "",
                              row["SIGNOR_ID"], row["PMID"], details=details,
                              identity=(row["SIGNOR_ID"], first.original, second.original,
                                        row["EFFECT"], row["DIRECT"], row["TAX_ID"],
                                        row["CELL_DATA"], row["TISSUE_DATA"]))


def evidence_tuple(source, record):
    """Serialize a normalized observation and derive a stable evidence ID.

    Returns
    -------
    tuple
        Example prefix: ("xlinkdb:<digest>", "O60885:P10275", "xlinkdb").
    """
    first, second = record.first, record.second
    key = pair_key(first.accession, second.accession)
    identity = record.identity or (record.original_id, first.original, second.original)
    signature = json.dumps((source, key, record.publication, record.method, identity))
    digest = hashlib.sha256(signature.encode()).hexdigest()[:32]
    details = json.dumps(record.details, ensure_ascii=False, separators=(",", ":"), sort_keys=True)
    compressed = zlib.compress(details.encode(), level=1)
    return (
        f"{source}:{digest}", key, source, record.kind, first.accession, second.accession,
        first.isoform, second.isoform, first.original, second.original,
        record.publication, record.method, record.original_id, record.condition,
        compressed if len(compressed) < len(details) else details,
    )


def decode_details(payload):
    """Read source details produced by evidence_tuple() from SQLite.

    Returns
    -------
    dict
        Example: {"cell_line": "HEK293", "bfdr": 0.01}.
    """
    return json.loads(zlib.decompress(payload) if isinstance(payload, bytes) else payload)


def load_source(db, parser, source, raw, identifiers, bfdr):
    """Load a bounded batch stream and retain source-level processing status.

    Returns
    -------
    dict
        Example: {"status": "ok", "protein_count": 300, "pair_count": 250}.
    """
    release, url, filenames = SOURCES[source]
    counters = Counter()
    coverage = set()
    provenance = {"release": release, "url": url, "files": []}
    missing = []
    for filename in filenames:
        path = raw / filename
        if not path.is_file():
            missing.append(filename)
            continue
        stat = path.stat()
        info = {"name": filename, "bytes": stat.st_size, "modified_ns": stat.st_mtime_ns}
        if filename == "psi-mi.obo":
            info["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        provenance["files"].append(info)

    # Roll back a failed source in full so partial evidence cannot look complete.
    status = "missing_inputs" if missing else "ok"
    error = f"Missing {', '.join(missing)}" if missing else None
    if not missing:
        db.execute("SAVEPOINT load_source")
        try:
            args = {"bfdr": bfdr} if source == "human_cell_map" else {}
            for record in parser(raw, identifiers, coverage, counters, **args):
                coverage.update((record.first.accession, record.second.accession))
                if source == "human_cell_map":
                    db.execute(
                        """INSERT INTO bioid VALUES (?, ?, ?)
                           ON CONFLICT(bait, prey) DO UPDATE
                           SET bfdr = min(excluded.bfdr, bfdr)""",
                        (record.first.accession, record.second.accession, record.details["bfdr"]),
                    )
                if record.first.accession != record.second.accession:
                    result = db.execute(
                        "INSERT OR IGNORE INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                        evidence_tuple(source, record),
                    )
                    counters["stored_observations" if result.rowcount else "duplicates"] += 1
            db.executemany("INSERT INTO coverage VALUES (?, ?)",
                           ((source, protein) for protein in sorted(coverage)))
        except (BadZipFile, csv.Error, KeyError, OSError, ValueError) as failure:
            db.execute("ROLLBACK TO load_source")
            status, error = "processing_failure", str(failure)
        db.execute("RELEASE load_source")

    if source == "intact":
        provenance["release"] = counters.pop("snapshot_member_date", None)
    db.execute("INSERT INTO source VALUES (?, ?, ?)", (
        source, status, json.dumps({**provenance, "error": error}, sort_keys=True),
    ))
    return {
        "status": status, "error": error, **provenance, "counts": dict(counters),
        "protein_count": len(coverage) if status == "ok" else None,
    }


PROXIMITY = frozenset({
    "direct_bioid", "xlms_context_uncertain", "xlms_baseline",
    "fret_bret_baseline", "direct_binding", "y2h", "affinity",
})


def bioid_fingerprints(db):
    """Create a row-normalized sparse prey × bait matrix from significant edges.

    Returns
    -------
    tuple
        Example shape: ({"P10275": 0}, CSR matrix of shape (1, 2)).
    """
    from numpy import array, log, sqrt
    from scipy.sparse import csr_matrix, diags

    edges = db.execute("SELECT bait, prey FROM bioid ORDER BY bait, prey").fetchall()
    preys = {name: index for index, name in enumerate(sorted({prey for _, prey in edges}))}
    baits = {name: index for index, name in enumerate(sorted({bait for bait, _ in edges}))}
    sizes = Counter(bait for bait, _ in edges)
    columns = [baits[bait] for bait, _ in edges]
    rows = [preys[prey] for _, prey in edges]
    weights = array([log((len(preys) + 1) / (sizes[bait] + 1)) + 1 for bait, _ in edges])
    matrix = csr_matrix((weights, (rows, columns)), shape=(len(preys), len(baits)))
    if preys:
        inverse = 1 / sqrt(matrix.multiply(matrix).sum(axis=1).A1)
        matrix = (diags(inverse) @ matrix).tocsr()
    return preys, matrix


def curated_coverage(db, directory, *, min_shared, moderate, strong):
    """Measure molecular-evidence coverage after HPA gating on curated pairs.

    Returns
    -------
    dict
        Example: {"hpa_compatible_pairs": 6, "additional_proximity_pairs": 3}.
    """
    curated = directory / "curated_experimental_pairs.csv"
    candidates = directory / CROSSWALK
    if not curated.is_file() or not (directory / "protein_expression_evidence.parquet").is_file():
        return {"status": "missing_inputs"}
    with curated.open(encoding="utf-8-sig", newline="") as stream:
        curated_pairs = {tuple(sorted((row["target_1"], row["target_2"])))
                         for row in csv.DictReader(stream)}
    reference_pair = ("AR", "BRD4")
    pairs = curated_pairs | {reference_pair}
    symbols = sorted({symbol for pair in pairs for symbol in pair})
    targets = {item["query"]: item for item in
               resolve_crosswalk_targets(symbols, crosswalk=candidates)}
    localization = load_localization(
        {target["ensembl_id"] for target in targets.values() if target["found"]}, directory,
    )
    preys, matrix = bioid_fingerprints(db)
    assessed = {}
    counts = Counter()
    reference = {}
    for first, second in sorted(pairs, key=lambda pair: (pair != reference_pair, pair)):
        a, b = targets[first], targets[second]
        is_reference = (first, second) == reference_pair
        in_curated = (first, second) in curated_pairs
        if not a["found"] or not b["found"]:
            counts["unresolved_curated_pairs"] += in_curated
            if is_reference:
                reference = {"status": "unresolved_identifiers"}
            continue
        ids = a["uniprot_id"], b["uniprot_id"]
        key = pair_key(*ids)
        if in_curated and key in assessed:
            continue
        hpa = assess_spatial_codistribution(a, b, directory, localization=localization)
        compatible = hpa["spatial_score"] in (1, 2)
        if in_curated:
            assessed[key] = compatible
            counts["resolved_curated_pairs"] += 1
        if in_curated and compatible:
            counts["hpa_compatible_pairs"] += 1
        if not compatible and not is_reference:
            continue

        evidence = db.execute(
            "SELECT source, kind, count(*) FROM evidence WHERE pair_id = ? GROUP BY source, kind",
            (key,),
        ).fetchall()
        source_kinds = {kind for _, kind, _ in evidence}
        shared = similarity = None
        # Compute sparse cosine only for HPA-compatible proteins covered as prey.
        if compatible and all(protein in preys for protein in ids):
            left, right = (matrix[preys[protein]] for protein in ids)
            overlap = left.multiply(right)
            shared, similarity = overlap.nnz, min(1.0, float(overlap.sum()))
            if shared >= min_shared and similarity >= moderate:
                band = "strong" if similarity >= strong else "moderate"
                source_kinds.add(f"shared_bioid_{band}")
                counts[f"shared_bioid_{band}"] += in_curated
        additional = bool(source_kinds & PROXIMITY or any(
            kind.startswith("shared_bioid_") for kind in source_kinds
        ))
        if in_curated and compatible and additional:
            counts["additional_proximity_pairs"] += 1
        if in_curated and compatible and "causal_annotation" in source_kinds:
            counts["pairs_with_causal_annotations"] += 1
        if is_reference:
            reference = {
                "pair_id": key, "hpa_match": hpa["spatial_match"],
                "shared_compartments": hpa["shared_compartments"],
                "evidence": [{"source": source, "kind": kind, "records": count}
                             for source, kind, count in evidence],
                "shared_baits": shared, "neighborhood_similarity": similarity,
                "additional_proximity_evidence": additional,
            }

    total = counts["hpa_compatible_pairs"]
    extra = counts["additional_proximity_pairs"]
    return {
        "status": "ok", "input_symbol_pairs": len(curated_pairs),
        "resolved_pairs": counts["resolved_curated_pairs"],
        "unresolved_pairs": counts["unresolved_curated_pairs"],
        "unresolved_identifiers": [result for result in targets.values() if not result["found"]],
        "hpa_compatible_pairs": total, "additional_proximity_pairs": extra,
        "additional_proximity_percent": 100 * extra / total if total else None,
        "pairs_with_causal_annotations": counts["pairs_with_causal_annotations"],
        "strong_shared_bioid_pairs": counts["shared_bioid_strong"],
        "moderate_shared_bioid_pairs": counts["shared_bioid_moderate"],
        "ar_brd4": reference,
    }


def preprocess(raw, directory, *, bfdr=DEFAULT_BFDR, min_shared=DEFAULT_SHARED_BAITS,
               moderate=DEFAULT_MODERATE_SIMILARITY, strong=DEFAULT_STRONG_SIMILARITY):
    """Build and publish the spatial evidence SQLite index and coverage audit.

    Parameters
    ----------
    raw : Path
        Local raw spatial datasets and PSI-MI ontology.
    directory : Path
        Output directory containing the existing generated gene crosswalk and
        optional curated evidence and HPA localization inputs.
    bfdr : float
        Maximum BFDR retained from Human Cell Map.
    min_shared : int
        Minimum shared significant baits for the coverage report.
    moderate, strong : float
        Cosine thresholds used for the curated coverage report.

    Returns
    -------
    dict
        Example: {"schema_version": 1, "sources": {"intact": {"status": "ok"}}}.
    """
    if not 0 <= bfdr <= 1 or not 0 <= moderate <= strong <= 1 or min_shared < 1:
        raise ValueError("Use BFDR and ordered similarities in [0, 1] and a positive bait count")
    identifiers = HumanIdentifiers(directory / CROSSWALK, raw / "hgnc_complete_set.tsv")
    parsers = {"human_cell_map": cell_map, "xlinkdb": xlinkdb,
               "intact": intact, "signor": signor}
    report = {
        "schema_version": VERSION, "bioid_bfdr": bfdr, "minimum_shared_baits": min_shared,
        "moderate_similarity": moderate, "strong_similarity": strong,
        "sources": {},
    }

    # Build in the output directory for an atomic replacement on the same disk.
    with tempfile.TemporaryDirectory(prefix="spatial-build-", dir=directory) as temporary:
        staging = Path(temporary)
        db = sqlite3.connect(staging / DATABASE)
        try:
            db.execute(f"PRAGMA user_version = {VERSION}")
            db.executescript(SCHEMA)
            for source, parser in parsers.items():
                print(f"Processing {source}", flush=True)
                report["sources"][source] = load_source(
                    db, parser, source, raw, identifiers, bfdr,
                )
            db.executemany("INSERT INTO identifier_issue VALUES (?, ?, ?, ?, ?)", (
                (source, original, status, json.dumps(alternatives), occurrences)
                for (source, original, status, alternatives), occurrences
                in identifiers.issues.items()
            ))
            db.execute("CREATE INDEX evidence_pair ON evidence (pair_id, source, kind)")
            db.execute("CREATE INDEX evidence_source ON evidence (source, pair_id)")
            for source, counts in report["sources"].items():
                if counts["status"] == "ok":
                    counts["pair_count"], = db.execute(
                        "SELECT count(DISTINCT pair_id) FROM evidence WHERE source = ?", (source,)
                    ).fetchone()
                    counts["evidence_by_kind"] = dict(db.execute(
                        "SELECT kind, count(*) FROM evidence WHERE source = ? GROUP BY kind",
                        (source,),
                    ))
                else:
                    counts["pair_count"] = None
                counts["identifier_issues"] = {
                    status: {"unique_identifier_values": distinct, "occurrences": total}
                    for status, distinct, total in db.execute(
                        """SELECT status, count(DISTINCT identifier), sum(occurrences)
                           FROM identifier_issue WHERE source = ? GROUP BY status""", (source,)
                    )
                }
            db.execute("DROP INDEX evidence_source")
            try:
                report["curated_validation"] = curated_coverage(
                    db, directory, min_shared=min_shared, moderate=moderate, strong=strong,
                )
            except (ImportError, OSError, ValueError) as failure:
                report["curated_validation"] = {"status": "processing_failure", "error": str(failure)}
            report["xlms_overlap"] = {"status": "bartolec_not_processed"}
            db.commit()
            db.execute("VACUUM")
        finally:
            db.close()
        report["index_bytes"] = (staging / DATABASE).stat().st_size
        (staging / AUDIT).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        (staging / DATABASE).replace(directory / DATABASE)
        (staging / AUDIT).replace(directory / AUDIT)
    return report


def main():
    """Run the local preprocessing CLI.

    Examples
    --------
    Example output: "Wrote spatial_evidence.sqlite and spatial_preprocessing_audit.json".
    """
    data = Path(__file__).resolve().parents[1] / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, default=data)
    parser.add_argument("--bioid-bfdr", type=float, default=DEFAULT_BFDR)
    parser.add_argument("--minimum-shared-baits", type=int, default=DEFAULT_SHARED_BAITS)
    parser.add_argument("--moderate-similarity", type=float, default=DEFAULT_MODERATE_SIMILARITY)
    parser.add_argument("--strong-similarity", type=float, default=DEFAULT_STRONG_SIMILARITY)
    args = parser.parse_args()
    report = preprocess(
        args.raw_dir or args.output_dir / "raw", args.output_dir, bfdr=args.bioid_bfdr,
        min_shared=args.minimum_shared_baits, moderate=args.moderate_similarity,
        strong=args.strong_similarity,
    )
    print(f"Wrote {DATABASE} and {AUDIT}")
    for source, result in report["sources"].items():
        print(f"{source}: {result['status']} ({result['protein_count']} proteins, "
              f"{result['pair_count']} pairs)")
    failed = any(entry["status"] != "ok" for entry in report["sources"].values())
    return int(failed or report["curated_validation"]["status"] == "processing_failure")


if __name__ == "__main__":
    raise SystemExit(main())
