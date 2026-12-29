"""Verify curated cancer matching and RIPTAC-like safety routing."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import pandas as pd

from tools.curated_pairs import load_curated_pairs
from tools.riptac.candidates import curated_orientations
from tools.safety.screen import screen_riptac_safety


CATALOG = {"version": "test", "tumor_types": [
    {"code": "LUNG", "name": "Lung Cancer", "parent": "TISSUE"},
    {"code": "LUAD", "name": "Lung Adenocarcinoma", "parent": "LUNG"},
    {"code": "LUSC", "name": "Lung Squamous", "parent": "LUNG"},
]}


class CuratedPairsTests(TestCase):
    """Exercise precision at the cancer and eligibility boundaries."""

    def test_branch_and_subtype_rules(self):
        """Keep specific in vitro evidence and permit broader in vivo matching."""
        common = {"target_1": "AR", "target_2": "BRD4", "cell_line": "",
                  "doi_or_source": "10.1234/example", "pmid": "", "RIPTAC?": "Y"}
        contexts = [
            ("narrow", {"TISSUE": ["LUAD"]}, "in_vitro"),
            ("sibling", {"LUNG": ["LUSC"]}, "in_vitro"),
            ("upstream", {"LUNG": ["unmapped subtype"]}, "in_vitro"),
            ("animal", {"LUNG": ["unmapped subtype"]}, "in_vitro;in_vivo"),
            ("approval", {"LUNG": []}, "approved"),
        ]
        with TemporaryDirectory() as folder:
            data_dir = Path(folder)
            with (data_dir / "curated_experimental_pairs.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(
                    stream, [*common, "evidence_id", "cancer_type", "experimental_model"],
                )
                writer.writeheader()
                for identifier, cancer, model in contexts:
                    writer.writerow({**common, "evidence_id": identifier,
                                     "cancer_type": json.dumps(cancer), "experimental_model": model})
            rows = load_curated_pairs({"cancer_id": "LUAD"}, CATALOG, data_dir)
        self.assertEqual([row["curated"]["evidence_id"] for row in rows],
                         ["narrow", "animal", "approval"])

    def test_confirmed_in_vitro_orientation_can_fail_safety(self):
        """Keep a reported orientation in the shortlist despite missing cohort features."""
        pair = {
            "pair_id": "O60885:P10275",
            "target_a": {"gene_symbol": "BRD4", "uniprot_id": "O60885", "ensembl_id": "B"},
            "target_b": {"gene_symbol": "AR", "uniprot_id": "P10275", "ensembl_id": "A"},
            "evidence": [{"curated": {"riptac": True, "advanced": False,
                                      "target_1": "AR", "target_1_role": "anchor",
                                      "target_2": "BRD4", "target_2_role": "effector"}}],
        }
        with patch("tools.riptac.candidates.load_localization", return_value={}):
            rows = curated_orientations([pair], pd.DataFrame(columns=["ensembl_id"]),
                                        "PRAD", Path("data"))
        orientation, = rows.values()
        self.assertEqual(orientation["anchor_id"], "P10275")
        self.assertEqual(orientation["biological_tier"], 2)
        self.assertEqual(orientation["spatial"]["spatial_score"], 2)
        self.assertTrue(orientation["curated_shortlist"])
        self.assertFalse(orientation["curated_direct_eligible"])
        with patch("tools.safety.screen.assess_target_safety", return_value={
            "safety_status": "flagged", "safety_score": 0,
            "evidence_status": "sufficient", "red_flags": [{"reason": "test flag"}],
        }):
            result = screen_riptac_safety([orientation])
        self.assertEqual(result["eligible_orientations"], [])
        self.assertEqual(len(result["excluded_orientations"]), 1)
