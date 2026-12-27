"""Unit tests for cancer input resolution."""

import unittest

from tools.cancer_resolution.cancer import (
    _cancer_record,
    _index_catalog,
    resolve_broad_cancer,
    resolve_cancer,
)


CATALOG = {
    "version": "test-release",
    "tumor_types": [
        {"code": "LUNG", "name": "Lung Cancer", "parent": "TISSUE"},
        {
            "code": "NSCLC",
            "name": "Non-Small Cell Lung Cancer",
            "parent": "LUNG",
            "aliases": ["shared alias"],
        },
        {
            "code": "LUAD",
            "name": "Lung Adenocarcinoma",
            "parent": "NSCLC",
            "aliases": ["shared alias", "lung adeno"],
        },
        {"code": "MEL", "name": "Melanoma", "parent": "TISSUE"},
    ],
}


class ResolveCancerTests(unittest.TestCase):
    """Exercise the public cancer resolution contract."""

    def test_resolves_code_name_and_alias(self):
        """Resolve equivalent inputs to the same versioned cancer record."""
        for query in (" luad ", "lung AdEnoCarCinoMa", "Lung-Adeno"):
            with self.subTest(query=query):
                self.assertEqual(
                    resolve_cancer(query, CATALOG),
                    {
                        "status": "resolved",
                        "cancer": {
                            "cancer_id": "LUAD",
                            "name": "Lung Adenocarcinoma",
                            "aliases": ["shared alias", "lung adeno"],
                            "ontology_version": "test-release",
                            "descendant_codes": [],
                        },
                        "alternatives": [],
                        "message": None,
                    },
                )

    def test_limits_descendants_to_the_selected_branch(self):
        """Follow multiple levels while excluding sibling branches."""
        for query, expected in (
            ("LUNG", ["LUAD", "NSCLC"]),
            ("non small cell lung cancer", ["LUAD"]),
        ):
            with self.subTest(query=query):
                result = resolve_cancer(query, CATALOG)
                self.assertEqual(result["status"], "resolved")
                descendants = result["cancer"]["descendant_codes"]
                self.assertEqual(descendants, expected)

    def test_resolves_local_aliases_without_catalog_aliases(self):
        """Resolve approved aliases for rows with no catalog aliases.

        Returns
        -------
        None
            Expected result fields are {"status": "resolved",
            "cancer": {"cancer_id": "PCM", "name": "Plasma Cell Myeloma"}}.
        """
        cases = (
            ("PCM", "Plasma Cell Myeloma", ("Myeloma", "multiple myeloma")),
            ("LUAD", "Lung Adenocarcinoma", ("lung adeno",)),
            ("AML", "Acute Myeloid Leukemia", ("acute myeloid",)),
            ("OVARY", "Ovary/Fallopian Tube", (" Ovarian ",)),
        )
        for code, name, aliases in cases:
            row = {"code": code, "name": name}
            catalog = {"version": "test-release", "tumor_types": [row]}
            expected = resolve_cancer(code, catalog)
            self.assertEqual(expected["status"], "resolved")
            for query in (*aliases, name):
                with self.subTest(query=query):
                    self.assertEqual(resolve_cancer(query, catalog), expected)
            self.assertNotIn("aliases", row)

    def test_suggestions_require_an_explicit_cancer_code(self):
        """Return an actionable message without resolving a suggested code.

        Returns
        -------
        None
            A suggestion keeps {"status": "not_found", "cancer": None}.
        """
        lymphoma = {
            "code": "DLBCLNOS", "name": "Diffuse Large B-Cell Lymphoma, NOS",
        }
        catalog = {**CATALOG, "tumor_types": [*CATALOG["tumor_types"], lymphoma]}
        for query, code in (
            ("non-small cell lung", "NSCLC"),
            ("non-small lung cancer", "NSCLC"),
            ("diffuse large B-cell", "DLBCLNOS"),
        ):
            with self.subTest(query=query):
                result = resolve_cancer(query, catalog)
                self.assertEqual(result["status"], "not_found")
                self.assertIsNone(result["cancer"])
                self.assertIn(f"Enter {code}", result["message"])

    def test_broad_lung_query_only_offers_mapped_descendants(self):
        """Keep mapped lung descendants and leave other branches out.

        Returns
        -------
        None
            The result contains {"choices": {"LUAD": "Lung Adenocarcinoma"}}.
        """
        mapping = {"cancers": {
            "LUNG": {"tcga_status": "no_explicit_mapping"},
            "NSCLC": {"tcga_status": "no_explicit_mapping"},
            "LUAD": {"tcga_status": "explicit"},
            "MEL": {"tcga_status": "explicit"},
        }}
        result = resolve_broad_cancer(" Lung cancer ", CATALOG, mapping)
        self.assertEqual(result["choices"], {"LUAD": "Lung Adenocarcinoma"})
        self.assertIsNone(resolve_broad_cancer("LUAD", CATALOG, mapping))

    def test_short_colorectal_query_offers_colon_and_rectal_cohorts(self):
        """Treat the short and full colorectal queries as the same branch.

        Returns
        -------
        None
            Expected choices are {"COAD": "Colon Adenocarcinoma",
            "READ": "Rectal Adenocarcinoma"}.
        """
        catalog = {"version": "test-release", "tumor_types": [
            {"code": "COADREAD", "name": "Colorectal Adenocarcinoma"},
            {"code": "COAD", "name": "Colon Adenocarcinoma", "parent": "COADREAD"},
            {"code": "READ", "name": "Rectal Adenocarcinoma", "parent": "COADREAD"},
        ]}
        mapping = {"cancers": {
            "COAD": {"tcga_status": "explicit"},
            "READ": {"tcga_status": "explicit"},
        }}
        expected = {"COAD": "Colon Adenocarcinoma", "READ": "Rectal Adenocarcinoma"}
        for query in ("colorectal", "colorectal cancer"):
            with self.subTest(query=query):
                result = resolve_broad_cancer(query, catalog, mapping)
                self.assertEqual(result["choices"], expected)

    def test_broad_leukemia_uses_the_same_cohort_filter(self):
        """Handle both spellings and offer no choices when none are mapped.

        Returns
        -------
        None
            Only {"choices": {"AML": "Acute Myeloid Leukemia"}} is offered
            when CML lacks a mapping.
        """
        catalog = {"version": "test-release", "tumor_types": [
            {"code": "AML", "name": "Acute Myeloid Leukemia"},
            {"code": "CML", "name": "Chronic Myelogenous Leukemia"},
        ]}
        mapping = {"cancers": {"AML": {"tcga_status": "explicit"}}}
        for query in ("leukemia", "leukaemia"):
            with self.subTest(query=query):
                result = resolve_broad_cancer(query, catalog, mapping)
                self.assertEqual(result["choices"], {"AML": "Acute Myeloid Leukemia"})
        result = resolve_broad_cancer("leukemia", catalog, {"cancers": {}})
        self.assertEqual(result["choices"], {})
        self.assertIn("No cancer types", result["message"])

    def test_ambiguous_canonical_name_shows_tissues(self):
        """Ask for a code when identical labels represent different tissues.

        Returns
        -------
        None
            The message includes labels such as "OYST — Yolk Sac Tumor (Ovary)".
        """
        rows = [
            {"code": "OYST", "name": "Yolk Sac Tumor", "tissue": "Ovary"},
            {"code": "TYST", "name": "Yolk Sac Tumor", "tissue": "Testis"},
        ]
        catalog = {"version": "test-release", "tumor_types": rows}
        result = resolve_cancer("Yolk Sac Tumor", catalog)
        self.assertEqual(result["status"], "ambiguous")
        self.assertIsNone(result["cancer"])
        self.assertIn("Which cancer do you want to search?", result["message"])
        for row in rows:
            self.assertIn(f'{row["code"]} — {row["name"]} ({row["tissue"]})',
                          result["message"])

    def test_returns_alternatives_for_ambiguous_alias(self):
        """Return both matches without selecting either cancer."""
        result = resolve_cancer("shared alias", CATALOG)
        self.assertEqual(result["status"], "ambiguous")
        self.assertIsNone(result["cancer"])
        self.assertEqual(
            [record["cancer_id"] for record in result["alternatives"]],
            ["LUAD", "NSCLC"],
        )

    def test_distinguishes_invalid_and_unknown_queries(self):
        """Distinguish blank input from a term absent from the catalog."""
        for query, status in ((" - ", "invalid"), ("unlisted", "not_found")):
            with self.subTest(query=query):
                result = resolve_cancer(query, CATALOG)
                self.assertEqual(result["status"], status)
                self.assertIsNone(result["cancer"])
                self.assertEqual(result["alternatives"], [])
                self.assertTrue(result["message"])

    def test_rejects_invalid_catalogs(self):
        """Report missing metadata and duplicate normalized codes."""
        duplicate = {
            **CATALOG,
            "tumor_types": [
                *CATALOG["tumor_types"],
                {"code": "luad", "name": "Duplicate"},
            ],
        }
        for catalog in ({}, duplicate):
            with self.subTest(catalog=catalog):
                result = resolve_cancer("LUAD", catalog)
                self.assertEqual(result["status"], "error")
                self.assertIsNone(result["cancer"])
                self.assertTrue(result["message"])
    
    def test_index_cat(self):
        '''user: test cancer catalog indexing'''
        rows, child = _index_catalog(CATALOG["tumor_types"])
        self.assertEqual(rows, {"LUNG": {"name": "Lung Cancer", "aliases": []},
                                "NSCLC": {"name": "Non-Small Cell Lung Cancer",
                                          "aliases": ['shared alias']},
                                "LUAD": {"name": "Lung Adenocarcinoma", 
                                         "aliases": ["shared alias",
                                                     "lung adeno"]},
                                "MEL": {"name": "Melanoma", "aliases": []}})
        self.assertEqual(child, {"TISSUE": ["LUNG", "MEL"], "LUNG": ["NSCLC"],
                                 "NSCLC": ["LUAD"]})

    def test_cancer_record(self):
        '''user: test cancer record normalizing'''
        r, c = _index_catalog(CATALOG["tumor_types"])
        result = _cancer_record("LUNG", r, c, CATALOG["version"])
        self.assertEqual(result, {"cancer_id": "LUNG", "name": "Lung Cancer",
                                  "aliases": [], 
                                  "ontology_version": "test-release",
                                  "descendant_codes": ["LUAD", "NSCLC"]})


if __name__ == "__main__":
    unittest.main()
