"""Human-reviewed sample phenotype manifests for GEO datasets."""
from __future__ import annotations
import json
from pathlib import Path
from typing import Any

ALLOWED_FOCI = {"gray_vs_pigmented", "repigmentation_intervention", "prevention", "other"}

def _load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text(encoding="utf-8"))

def create_group_template(manifest_path: str | Path, accession: str, out_path: str | Path) -> dict[str, Any]:
    """Create a blank group-assignment template; never infer sample phenotypes."""
    manifest = _load_json(manifest_path)
    match = next((item for item in manifest.get("datasets", [])
                  if item.get("accession", "").upper() == accession.upper()), None)
    if match is None:
        raise ValueError(f"{accession} is not present in the supplied GEO matrix manifest")
    samples = []
    for sample in match.get("samples", []):
        samples.append({
            "geo_accession": sample.get("geo_accession", ""),
            "title": sample.get("title", ""),
            "source_name_ch1": sample.get("source_name_ch1", ""),
            "characteristics": {key: value for key, value in sample.items()
                                if key.startswith("characteristics_ch")},
            "assigned_group": "",
            "assignment_evidence": "",
        })
    template = {
        "metadata": {
            "accession": match["accession"], "organism": "", "tissue": "",
            "phenotype_focus": "", "matrix_type": "",
            "source_record_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={match['accession']}",
            "publication_pmids": [], "verified_by_human": False, "verification_note": "",
            "warning": "All group assignments are intentionally blank. Review the GEO record and linked publication before assigning any phenotype."
        },
        "samples": samples,
    }
    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(template, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return template

def validate_group_manifest(data: dict[str, Any], expected_sample_ids: list[str]) -> list[str]:
    """Return validation errors; a valid manifest must be explicitly human-verified."""
    errors: list[str] = []
    metadata = data.get("metadata", {})
    for field in ("accession", "organism", "tissue", "phenotype_focus", "matrix_type",
                  "source_record_url", "verification_note"):
        if not str(metadata.get(field, "")).strip():
            errors.append(f"metadata.{field} is required")
    if metadata.get("phenotype_focus") not in ALLOWED_FOCI:
        errors.append(f"metadata.phenotype_focus must be one of {sorted(ALLOWED_FOCI)}")
    if metadata.get("verified_by_human") is not True:
        errors.append("metadata.verified_by_human must be true after source review")
    if not isinstance(metadata.get("publication_pmids", []), list):
        errors.append("metadata.publication_pmids must be a list")
    samples = data.get("samples", [])
    if not isinstance(samples, list):
        return errors + ["samples must be a list"]
    observed: list[str] = []
    labels: set[str] = set()
    for index, sample in enumerate(samples):
        sample_id = str(sample.get("geo_accession", "")).strip()
        group = str(sample.get("assigned_group", "")).strip()
        if not sample_id:
            errors.append(f"samples[{index}].geo_accession is required")
        observed.append(sample_id)
        if not group:
            errors.append(f"samples[{index}].assigned_group is required")
        else:
            labels.add(group)
        if not str(sample.get("assignment_evidence", "")).strip():
            errors.append(f"samples[{index}].assignment_evidence is required")
    if len(observed) != len(set(observed)):
        errors.append("duplicate sample IDs are not allowed")
    if set(observed) != set(expected_sample_ids):
        missing = sorted(set(expected_sample_ids) - set(observed))
        extra = sorted(set(observed) - set(expected_sample_ids))
        if missing:
            errors.append(f"missing samples: {missing}")
        if extra:
            errors.append(f"unexpected samples: {extra}")
    if len(labels) < 2:
        errors.append("at least two explicitly assigned biological groups are required")
    return errors
