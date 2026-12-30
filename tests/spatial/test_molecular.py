"""Regression checks for molecular-first spatial scoring."""

from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

from tools.spatial.molecular import MolecularEvidence, assess_shortlisted_sl_pairs
from tools.spatial_data_preprocess import DATABASE, SCHEMA, VERSION, Endpoint, Observation
from tools.spatial_data_preprocess import evidence_tuple
from tools.web.app import describe_spatial_evidence
from tools.web.jobs import run_screen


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
            sl_pair = {
                "pair_id": "O60885:P10275", "target_a": {"uniprot_id": "O60885"},
                "target_b": {"uniprot_id": "P10275"},
            }
            scored, = assess_shortlisted_sl_pairs([sl_pair], directory)
            self.assertEqual(scored["riptac_spatial_score"], 7)
            self.assertEqual(describe_spatial_evidence(scored)[0],
                             "Spatial compatibility 7/10 · experimental direct binding")

    def test_missing_index_uses_hpa_fallback(self):
        """Preserve eligible and missing HPA outcomes when the index is missing."""
        with TemporaryDirectory() as directory:
            evidence = MolecularEvidence(directory, {"P10275"}, {"O60885"})
            for hpa, expected in ((2, 1), (1, 1), (0, 0), (None, 0)):
                assessed = evidence.score("O60885:P10275", lambda: {"spatial_score": hpa})
                summary = evidence.summarize("O60885:P10275", assessed)
                self.assertEqual(summary["riptac_spatial_score"], expected)
                self.assertEqual(summary["spatial_source_status"]["intact"], "missing_index")

    def test_web_assesses_only_eligible_sl_pairs_before_degrader_lookup(self):
        """Keep the report annotation after safety and ahead of catalog search."""
        eligible = {
            "pair_id": "O60885:P10275", "target_a": {"uniprot_id": "O60885"},
            "target_b": {"uniprot_id": "P10275"},
            "safety": {"exclusion_reason": None},
        }
        excluded = {"pair_id": "P12345:Q67890"}
        beyond_limit = {"pair_id": "P11111:Q11111"}
        discoveries = (
            {"cancer_id": "PRAD"}, [eligible, excluded, beyond_limit], [],
            {"SL": {"candidates": 3, "curated_shortlist_count": 0}}, [],
        )
        catalog = {"pairs": [], "targets": {}, "compounds": {}, "sources": {}}
        with TemporaryDirectory() as directory, patch.multiple(
            "tools.web.jobs",
            discover_candidates=Mock(return_value=discoveries),
            screen_sl_safety=Mock(return_value={
                "eligible_pairs": [eligible], "excluded_pairs": [excluded],
            }),
            search_candidate_degraders=Mock(return_value=catalog),
        ):
            from tools.web import jobs

            data_dir = Path(directory)
            result = run_screen({"cancer": "PRAD", "pathway": "SL", "limit": 2},
                                data_dir, Mock())
            jobs.screen_sl_safety.assert_called_once_with([eligible, excluded])
            reported, riptac = jobs.search_candidate_degraders.call_args.args
            assessment, = reported
            self.assertEqual(assessment["pair_id"], eligible["pair_id"])
            self.assertEqual(assessment["riptac_spatial_score"], 0)
            self.assertEqual(riptac, [])
            self.assertEqual(result["pathway_stats"]["SL"]["excluded"], 1)
            self.assertTrue(any(f"{DATABASE} is missing" in warning
                                for warning in result["warnings"]))

