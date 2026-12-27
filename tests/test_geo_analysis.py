import gzip, json
import pytest
from hairrepigment.geo_analysis import classify_matrix, read_expression_matrix, prepare_analysis

def test_classify_raw_counts():
    assert classify_matrix([{"values":[0,120,300]},{"values":[2,450,900]}])["matrix_type"]=="raw_counts_candidate"

def test_read_matrix(tmp_path):
    p=tmp_path/"GSE1_series_matrix.txt.gz"
    with gzip.open(p,"wt") as f: f.write('!series_matrix_table_begin\\n"ID_REF"\\t"GSM1"\\t"GSM2"\\n"p1"\\t"2.3"\\t"4.1"\\n!series_matrix_table_end\\n')
    ids,rows=read_expression_matrix(p)
    assert ids==["GSM1","GSM2"] and rows[0]["values"]==[2.3,4.1]

def test_requires_human_verification(tmp_path):
    p=tmp_path/"groups.json"; p.write_text(json.dumps({"metadata":{"verified_by_human":False},"samples":[]}))
    with pytest.raises(ValueError,match="human-verified"): prepare_analysis(tmp_path/"x",p,tmp_path/"out")

def _valid_inputs(tmp_path):
    matrix=tmp_path/"matrix.txt"
    matrix.write_text('!series_matrix_table_begin\\n"ID_REF"\\t"GSM1"\\t"GSM2"\\t"GSM3"\\t"GSM4"\\n"p1"\\t"2.1"\\t"3.2"\\t"4.3"\\t"5.1"\\n"p2"\\t"3.1"\\t"4.2"\\t"5.3"\\t"6.1"\\n!series_matrix_table_end\\n')
    data={"metadata":{"accession":"GSE12345","organism":"Homo sapiens","tissue":"hair follicle","phenotype_focus":"gray_vs_pigmented","verified_by_human":True,"normalization_confirmed_by_human":True},"samples":[{"geo_accession":f"GSM{i}","assigned_group":"gray" if i<3 else "pigmented","assignment_evidence":"reviewed GEO record"} for i in range(1,5)]}
    gp=tmp_path/"groups.json"; gp.write_text(json.dumps(data))
    return matrix,gp

def test_prepare_exports_inputs_and_repigmentation_panel(tmp_path):
    matrix,gp=_valid_inputs(tmp_path)
    result=prepare_analysis(matrix,gp,tmp_path/"out")
    assert result["analysis_status"]=="prepared_not_run"
    assert result["contrast"] == {"numerator":"gray","denominator":"pigmented","interpretation": "Positive logFC means higher expression in gray/grey samples; negative means higher in pigmented samples."}
    assert (tmp_path/"out"/"run_limma.R").exists()
    assert (tmp_path/"out"/"expression.tsv").exists()
    assert (tmp_path/"out"/"contrast.tsv").exists()
    panel=(tmp_path/"out"/"repigmentation_gene_panel.tsv").read_text()
    assert "MITF" in panel and "TYR" in panel and "KIT" in panel and "CTNNB1" in panel

def test_blocks_unconfirmed_normalization(tmp_path):
    matrix,gp=_valid_inputs(tmp_path)
    data=json.loads(gp.read_text()); data["metadata"]["normalization_confirmed_by_human"]=False
    gp.write_text(json.dumps(data))
    with pytest.raises(ValueError,match="Normalization/log transformation"):
        prepare_analysis(matrix,gp,tmp_path/"out")

def test_requires_two_biological_replicates_per_group(tmp_path):
    matrix,gp=_valid_inputs(tmp_path)
    data=json.loads(gp.read_text())
    data["samples"][-1]["assigned_group"]="gray"
    gp.write_text(json.dumps(data))
    with pytest.raises(ValueError,match="two biological replicates"):
        prepare_analysis(matrix,gp,tmp_path/"out")
