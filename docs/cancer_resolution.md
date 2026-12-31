# Cancer and cell-model resolution

Enter an OncoTree code such as `LUAD` in the screening form. Cancer resolution selects the matching DepMap cell models and supplies the disease scope and cell-line context for [pair evidence retrieval](SL_pair.md). Although some cancer names will be automatically handled by UI, it is recommended to use OncoTree code to avoid ambiguous cancer query.

## Inputs and handoff

| Step | Function | Inputs | Output |
| --- | --- | --- | --- |
| 1 | `tools/cancer_resolution/cancer.py` · `resolve_cancer(query, catalog)` | User query string and a versioned OncoTree catalog. The catalog has a `version` string and a `tumor_types` list with code, name, parent code, and aliases where available. | `CancerResolution`. An ambiguous name gives alternative codes the user can submit. |
| 2 | `tools/cancer_resolution/depmap.py` · `find_cell_models(cancer, model_csv)` | Resolved `Cancer` and a path to DepMap `Model.csv` with `ModelID`, `OncotreeCode`, `CellLineName`, and optional aliases. | Tuple containing a list of `CellModel` records and a source report. |

| Record                    | Fields                                                                                                                                  |
| ------------------------- | --------------------------------------------------------------------------------------------------------------------------------------- |
| `CancerResolution`        | `status` (`resolved`, `ambiguous`, `not_found`, `invalid`, or `error`), nullable `cancer`, `alternatives` list, and nullable `message`. |
| <a id="cancer"><`Cancer`> | `cancer_id` (OncoTree code), `name`, `aliases` list, `ontology_version`, and `descendant_codes` list.                                   |
| `CellModel`               | `depmap_id`, `name`, `aliases` list, and `oncotree_code`.                                                                               |

The web runner loads `data/raw/oncotree_2026_11_20.json` for both pathways. For SL, it then reads `data/raw/Model.csv` to select models for the resolved cancer code and its descendants. The CRISPR and SynLethDB adapters use model IDs and normalized cell-line aliases to match experimental context. Ambiguous cell-line matches stay unresolved. RIPTAC-like discovery uses the model selections in `data/cancer_cohort_mapping.json`. [Web runner](../tools/web/jobs.py)

For broad queries such as `lung cancer`, `colorectal cancer`, and `leukemia`, the screen offers cancer types from the relevant OncoTree branches that have an explicit TCGA mapping. Choose a type to enable **Run screen**. The form asks for a choice even with one available type and reports when there are none. An explicit cancer name or code still uses the existing resolver.

The tests in `tests/cancer_resolution/` cover code and name matching, broad queries, ambiguous aliases, descendant scope, and model metadata selection and failure reporting.
