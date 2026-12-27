"""Resolve cancer names and codes against a versioned OncoTree catalog."""

from collections import defaultdict
import re
import unicodedata


LOCAL_ALIASES = {
    "AML": ("acute myeloid",),
    "LUAD": ("lung adeno",),
    "OVARY": ("ovarian",),
    "PCM": ("Myeloma", "Multiple Myeloma"),
}

QUERY_SUGGESTIONS = {
    "non small cell lung": "NSCLC",
    "non small lung cancer": "NSCLC",
    "diffuse large b cell": "DLBCLNOS",
}

BROAD_CANCER_BRANCHES = {
    "lung cancer": ("LUNG",),
    "breast cancer": ("BREAST",),
    "bowel cancer": ("BOWEL",),
    "colorectal": ("COADREAD",),
    "colorectal cancer": ("COADREAD",),
    "colon cancer": ("COAD",),
    "rectal cancer": ("READ",),
    "prostate cancer": ("PROSTATE",),
    "pancreatic cancer": ("PANCREAS",),
    "kidney cancer": ("KIDNEY",),
    "renal cancer": ("KIDNEY",),
    "liver cancer": ("LIVER",),
    "bladder cancer": ("BLADDER",),
    "ovarian cancer": ("OVARY",),
    "uterine cancer": ("UTERUS",),
    "endometrial cancer": ("UCEC",),
    "cervical cancer": ("CERVIX",),
    "stomach cancer": ("STAD",),
    "gastric cancer": ("STAD",),
    "esophageal cancer": ("ESCA", "ESCC"),
    "thyroid cancer": ("THYROID",),
    "brain cancer": ("BRAIN",),
    "brain tumor": ("BRAIN",),
    "glioma": ("DIFG", "ENCG"),
    "skin cancer": ("SKIN",),
    "bone cancer": ("BONE",),
    "testicular cancer": ("TESTIS",),
    "head and neck cancer": ("HEAD_NECK",),
    "lymphoma": ("HL", "NHL"),
    "blood cancer": ("MYELOID", "LYMPH"),
    "leukemia": ("ALAL", "AML", "CML", "CMML", "BLL", "TLL", "CLLSLL", "HCL"),
    "soft tissue sarcoma": ("SOFT_TISSUE",),
    "sarcoma": ("BONE", "SOFT_TISSUE"),
}


def _normalize_name(value: str) -> str:
    """Normalize a cancer name or alias for exact matching.

    Parameters
    ----------
    value : str
        A query, cancer name, or alias.

    Returns
    -------
    str
        Case-folded words separated by single spaces.
    """
    value = unicodedata.normalize("NFKC", value).casefold()
    return " ".join(re.findall(r"[^\W_]+", value))


def _index_catalog(tumor_types: list[dict]) -> tuple[dict, dict]:
    """Index tumor types by code and group them under their parents.

    Parameters
    ----------
    tumor_types : list of dict
        OncoTree rows with code, name, and optional parent and aliases.

    Returns
    -------
    tuple of dict
        Rows by normalized code and child codes by normalized parent code.
    """
    rows = {}
    children = defaultdict(list)
    for row in tumor_types:
        code = row["code"].strip().upper()
        name = row["name"].strip()
        parent = (row.get("parent") or "").strip().upper()
        aliases = row.get("aliases") or []
        if (
            not code
            or not name
            or code in rows
            or not isinstance(aliases, list)
            or any(not isinstance(alias, str) for alias in aliases)
        ):
            raise ValueError("Invalid or duplicate OncoTree tumor type.")
        # Keep project aliases alongside the catalog aliases in memory.
        local_aliases = [
            alias for alias in LOCAL_ALIASES.get(code, ()) if alias not in aliases
        ]
        rows[code] = {"name": name, "aliases": aliases + local_aliases}
        children[parent].append(code)
    return rows, children


def _cancer_record(
    code: str, rows: dict, children: dict, version: str
) -> dict:
    """Build a cancer record with its complete descendant scope.

    Parameters
    ----------
    code : str
        Selected OncoTree code.
    rows : dict
        Tumor types indexed by code.
    children : dict
        Child codes indexed by parent code.
    version : str
        OncoTree release identifier.

    Returns
    -------
    dict
        Cancer record with sorted descendant codes.
    """
    visited = {code}
    pending = list(children[code])
    while pending:
        child = pending.pop()
        if child not in visited:
            visited.add(child)
            pending.extend(children[child])
    return {
        "cancer_id": code,
        **rows[code],
        "ontology_version": version,
        "descendant_codes": sorted(visited - {code}),
    }


def resolve_cancer(query: str, catalog: dict) -> dict:
    """Resolve a cancer code, name, or alias without guessing among matches.

    Parameters
    ----------
    query : str
        Cancer name, alias, or OncoTree code supplied by the caller.
    catalog : dict
        Catalog with a release identifier in `version` and a nonempty list
        of OncoTree records in `tumor_types`. Each row has `code`, `name`,
        and optional `parent` and `aliases`.

    Returns
    -------
    dict
        Resolution status, selected cancer or None, candidate records,
    and a message when applicable. For example, an unknown query can return
    {"status": "not_found", "cancer": None, "alternatives": [],
    "message": "No OncoTree code, name, or alias matched the query."}.
    """
    result = {"cancer": None, "alternatives": [], "message": None}
    term = _normalize_name(query) if isinstance(query, str) else ""
    if not term:
        return {**result, "status": "invalid",
                "message": "Enter a cancer name or OncoTree code."}

    try:
        version = catalog["version"].strip()
        tumor_types = catalog["tumor_types"]
        if not version or not isinstance(tumor_types, list) or not tumor_types:
            raise ValueError("Expected a version and tumor types.")
        rows, children = _index_catalog(tumor_types)
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        return {**result, "status": "error",
                "message": f"Could not read the OncoTree catalog: {exc}"}

    # A code such as MEL selects its catalog row. The returned cancer
    # record carries that row's name and aliases for database lookups.
    code = query.strip().upper()
    if code in rows:
        matches = [code]
    else:
        matches = [
            code for code, row in rows.items()
            if term in map(_normalize_name, [row["name"], *row["aliases"]])
        ]
    candidates = [
        _cancer_record(code, rows, children, version)
        for code in sorted(matches)
    ]
    if len(candidates) == 1:
        return {**result, "status": "resolved", "cancer": candidates[0]}
    if candidates:
        # Show the tissue for each code so identical names can be distinguished.
        tissues = {
            row["code"].strip().upper(): row.get("tissue") for row in tumor_types
        }
        choices = []
        for candidate in candidates:
            code = candidate["cancer_id"]
            label = f'{code} — {candidate["name"]}'
            if tissues[code]:
                label += f" ({tissues[code]})"
            choices.append(label)
        return {**result, "status": "ambiguous", "alternatives": candidates,
                "message": "Which cancer do you want to search? Enter one of "
                "the following OncoTree codes. " + " · ".join(choices)}

    # Suggestions require a separate submission of the proposed code.
    code = QUERY_SUGGESTIONS.get(term)
    if code in rows:
        name = rows[code]["name"]
        return {**result, "status": "not_found", "message": (
            f"Did you mean {name} ({code})? Enter {code} to run that search."
        )}
    return {**result, "status": "not_found",
            "message": "No OncoTree code, name, or alias matched the query."}


def resolve_broad_cancer(query: str, catalog: dict, cohort_mapping: dict):
    """Return mapped cancer choices for a recognized broad search term.

    Parameters
    ----------
    query : str
        User-entered cancer name or OncoTree code.
    catalog : dict
        Version and OncoTree rows in the format accepted by resolve_cancer().
    cohort_mapping : dict
        Output of data_processors.build_mapping(), with cancers keyed by code.

    Returns
    -------
    dict or None
        None for a query outside the broad-term list. For example::

            {"choices": {"LUAD": "Lung Adenocarcinoma"},
             "message": "Choose a cancer type with a mapped TCGA cohort."}
    """
    term = _normalize_name(query).replace("leukaemia", "leukemia")
    roots = BROAD_CANCER_BRANCHES.get(term)
    if roots is None:
        return None

    # Collect catalog descendants and keep only explicitly mapped cohorts.
    rows, children = _index_catalog(catalog["tumor_types"])
    codes = set()
    for root in roots:
        if root in rows:
            record = _cancer_record(root, rows, children, catalog["version"])
            codes.update([root, *record["descendant_codes"]])
    cohorts = cohort_mapping["cancers"]
    choices = {
        code: rows[code]["name"] for code in sorted(codes)
        if cohorts.get(code, {}).get("tcga_status") == "explicit"
        and ("sarcoma" not in term or "sarcoma" in rows[code]["name"].casefold())
    }
    message = "Choose a cancer type with a mapped TCGA cohort."
    if not choices:
        message = (
            f'No cancer types for “{query.strip()}” have a mapped TCGA cohort '
            "in this data folder. Enter a different cancer name or OncoTree "
            "code to start a new search."
        )
    return {"choices": choices, "message": message}
