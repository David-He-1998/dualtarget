"""Regression tests for the offline molecular evidence index."""

import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from tools.identifiers import split_uniprot
from tools.spatial_data_preprocess import (
    Endpoint,
    HumanIdentifiers,
    Observation,
    SCHEMA,
    bioid_fingerprints,
    decode_details,
    evidence_tuple,
    intact_categories,
    load_source,
    method_family,
    pair_key,
    psi_mi,
)


class PreprocessTests(unittest.TestCase):
    """Test source normalization and the stored evidence contract."""

    def test_accession_isoform_and_ambiguous_mapping(self):
        """Retain an isoform and audit contested local aliases."""
        self.assertEqual(split_uniprot("uniprotkb:P10275-2"), ("P10275", "P10275-2"))
        self.assertIsNone(split_uniprot("NP_000035.2"))
        with TemporaryDirectory() as temporary:
            path = Path(temporary) / "crosswalk.jsonl"
            rows = [
                {"approved_gene_symbol": "AR", "uniprot_accession": "P10275",
                 "ensembl_id": "ENSG00000169083", "aliases": ["shared"]},
                {"approved_gene_symbol": "BRD4", "uniprot_accession": "O60885",
                 "aliases": ["shared"]},
            ]
            path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
            identifiers = HumanIdentifiers(path)
            self.assertEqual(
                identifiers.resolve("test", "ENSG00000169083.9").accession, "P10275",
            )
            self.assertIsNone(identifiers.resolve("test", "shared"))
            self.assertEqual(
                identifiers.issues["test", "shared", "ambiguous", ("O60885", "P10275")],
                1,
            )

    def test_reverse_direction_and_stable_evidence(self):
        """Join reverse pairs while preserving independent directed records."""
        ar = Endpoint("P10275", "AR")
        brd4 = Endpoint("O60885", "BRD4")
        forward = evidence_tuple("intact", Observation(
            "direct_bioid", ar, brd4, "BioID", "EBI-1", "1234",
        ))
        backward = evidence_tuple("intact", Observation(
            "direct_bioid", brd4, ar, "BioID", "EBI-2", "1234",
        ))
        self.assertEqual(forward[1], pair_key(ar.accession, brd4.accession))
        self.assertEqual(forward[1], backward[1])
        self.assertNotEqual(forward[0], backward[0])
        with sqlite3.connect(":memory:") as db:
            db.executescript(SCHEMA)
            db.executemany("INSERT OR IGNORE INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                           [forward, forward, backward])
            self.assertEqual(db.execute("SELECT count(*) FROM evidence").fetchone(), (2,))

    def test_intact_requires_method_and_context(self):
        """Cover ontology inheritance and experimental context guards."""
        with TemporaryDirectory() as temporary:
            path = Path(temporary) / "psi-mi.obo"
            path.write_text(
                "[Term]\nid: MI:0045\nname: experimental\n"
                "[Term]\nid: MI:0055\nname: FRET\nis_a: MI:0045 ! experimental\n"
                "[Term]\nid: MI:0012\nname: BRET\nis_a: MI:0055 ! FRET\n",
                encoding="utf-8",
            )
            _, children = psi_mi(path)
        families = {
            "experimental": method_family("MI:0045", children),
            "fret": method_family("MI:0055", children), "direct": {"MI:0407"},
            "physical": {"MI:0915"}, "causal": set(), "genetic": {"MI:0208"},
            "bioid": set(), "spr": set(), "y2h": set(), "affinity": set(),
        }
        for context, expected in (
            ("untreated live cells", "fret_bret_baseline"),
            ("taxid:9606(human)", "fret_bret_context_uncertain"),
            ("rapamycin added to live cells", "intact_induced"),
        ):
            with self.subTest(context=context):
                self.assertEqual(intact_categories("MI:0012", "MI:0915", context, families),
                                 (expected, False))
        self.assertEqual(intact_categories("MI:0000", "MI:0407", "", families), (None, False))
        self.assertEqual(intact_categories("MI:0012", "MI:0208", "", families), (None, False))

    def test_sparse_fingerprints(self):
        """Keep empty coverage and downweight baits with more significant prey."""
        with sqlite3.connect(":memory:") as db:
            db.executescript(SCHEMA)
            self.assertEqual(bioid_fingerprints(db)[1].shape, (0, 0))
            db.executemany("INSERT INTO bioid VALUES (?, ?, ?)", [
                ("B1", "AR", 0.01), ("B1", "BRD4", 0.001),
                ("B2", "AR", 0.01), ("B2", "BRD4", 0.001), ("B2", "other", 0.001),
            ])
            rows, matrix = bioid_fingerprints(db)
        first, second = matrix[rows["AR"]], matrix[rows["BRD4"]]
        self.assertAlmostEqual(first.multiply(second).sum(), 1)
        self.assertGreater(first[0, 0], first[0, 1])

    def test_source_details_round_trip(self):
        """Keep experimental details readable in either storage representation."""
        first = Endpoint("P10275", "AR")
        second = Endpoint("O60885", "BRD4")
        for details in ({}, {"condition": "untreated " * 30}):
            with self.subTest(details=details):
                row = evidence_tuple("intact", Observation(
                    "affinity", first, second, "MI:0096", details=details,
                ))
                self.assertEqual(decode_details(row[-1]), details)

    def test_failed_source_does_not_publish_partial_evidence(self):
        """Distinguish a processing failure from a successfully searched source."""
        def broken_parser(_raw, _identifiers, _coverage, _counts):
            """Yield one observation, then simulate an incompatible source row."""
            yield Observation("direct_binding", Endpoint("P10275", "AR"),
                              Endpoint("O60885", "BRD4"), "MI:0969", "EBI-1")
            raise ValueError("invalid row")

        with TemporaryDirectory() as temporary, sqlite3.connect(":memory:") as db:
            raw = Path(temporary)
            db.executescript(SCHEMA)
            (raw / "IntAct_human.zip").touch()
            (raw / "psi-mi.obo").touch()
            result = load_source(db, broken_parser, "intact", raw, None, 0.01)
            self.assertEqual(result["status"], "processing_failure")
            self.assertEqual(db.execute("SELECT count(*) FROM evidence").fetchone(), (0,))
