"""Regression checks for molecular-first spatial scoring."""

from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock

from tools.spatial.molecular import MolecularEvidence
from tools.spatial_data_preprocess import DATABASE, SCHEMA, VERSION, Endpoint, Observation
from tools.spatial_data_preprocess import evidence_tuple


class MolecularTests(unittest.TestCase):
    """Check molecular precedence, fallback, and older evidence indexes."""

    def test_direct_binding_skips_hpa_and_deduplicates_reverse_pair(self):
        """Use one strongest score irrespective of candidate orientation."""
        with TemporaryDirectory() as directory:
            with sqlite3.connect(Path(directory) / DATABASE) as db:
                db.executescript(SCHEMA)
                db.execute(f"PRAGMA user_version = {VERSION}")
                db.execute("INSERT INTO source VALUES ('intact', 'ok', '{}')")
                db.execute("INSERT INTO source VALUES ('signor', 'ok', '{}')")
                record = Observation("direct_binding", Endpoint("P10275", "AR"),
                                     Endpoint("O60885", "BRD4"), "MI:0969", "EBI-1")
                old_causal = Observation(
                    "causal_annotation", record.first, record.second, "binding", "SIGNOR-1",
                    details={"DIRECT": "YES", "MECHANISM": "binding", "TAX_ID": "9606",
                             "EFFECT": "up-regulates activity"},
                )
                db.executemany("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                               [evidence_tuple("intact", record),
                                evidence_tuple("signor", old_causal)])
            evidence = MolecularEvidence(directory, {"P10275"}, {"O60885"})
            fallback = Mock(return_value={"spatial_score": 2})
            assessed = evidence.score("O60885:P10275", fallback)
            fallback.assert_not_called()
            self.assertEqual(assessed, (7, None))
            summary = evidence.summarize("O60885:P10275", assessed)
            self.assertTrue(summary["direct_binding_supported"])
            self.assertNotIn("signor", summary["spatial_source_status"])

    def test_missing_index_uses_hpa_fallback(self):
        """Preserve eligible and missing HPA outcomes when the index is missing."""
        with TemporaryDirectory() as directory:
            evidence = MolecularEvidence(directory, {"P10275"}, {"O60885"})
            for hpa, expected in ((2, 1), (1, 1), (0, 0), (None, 0)):
                assessed = evidence.score("O60885:P10275", lambda: {"spatial_score": hpa})
                summary = evidence.summarize("O60885:P10275", assessed)
                self.assertEqual(summary["riptac_spatial_score"], expected)
                self.assertEqual(summary["spatial_source_status"]["intact"], "missing_index")

