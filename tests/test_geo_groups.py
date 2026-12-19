import json
from hairrepigment.geo_groups import create_group_template, validate_group_manifest

def test_template_keeps_groups_blank_and_preserves_samples(tmp_path):
    manifest = {"datasets": [{"accession": "GSE12345", "samples": [
        {"geo_accession": "GSM1", "title": "Sample A", "characteristics_ch1": "tissue: follicle"},
        {"geo_accession": "GSM2", "title": "Sample B", "characteristics_ch1": "tissue: follicle"},
    ]}]}
    source, output = tmp_path / "manifest.json", tmp_path / "groups.json"
    source.write_text(json.dumps(manifest))
    result = create_group_template(source, "GSE12345", output)
    assert result["metadata"]["verified_by_human"] is False
    assert [s["assigned_group"] for s in result["samples"]] == ["", ""]
    assert result["samples"][0]["characteristics"]["characteristics_ch1"] == "tissue: follicle"

def test_validator_accepts_explicitly_verified_exact_sample_roster():
    data = {"metadata": {
        "accession": "GSE12345", "organism": "Homo sapiens", "tissue": "hair follicle",
        "phenotype_focus": "gray_vs_pigmented", "matrix_type": "normalized_log2_microarray",
        "source_record_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12345",
        "publication_pmids": ["12345678"], "verified_by_human": True,
        "verification_note": "Checked GEO record and linked paper."},
        "samples": [
            {"geo_accession": "GSM1", "assigned_group": "pigmented", "assignment_evidence": "Paper methods."},
            {"geo_accession": "GSM2", "assigned_group": "gray", "assignment_evidence": "Paper methods."}]}
    assert validate_group_manifest(data, ["GSM1", "GSM2"]) == []

def test_validator_rejects_unverified_and_incomplete_sample_roster():
    data = {"metadata": {"phenotype_focus": "gray_vs_pigmented", "verified_by_human": False},
            "samples": [{"geo_accession": "GSM1", "assigned_group": "gray"}]}
    errors = validate_group_manifest(data, ["GSM1", "GSM2"])
    assert any("verified_by_human" in error for error in errors)
    assert any("missing samples" in error for error in errors)
    assert any("assignment_evidence" in error for error in errors)
