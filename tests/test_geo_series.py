import gzip
from pathlib import Path

import pytest

from hairrepigment.geo_series import matrix_url, inspect_series_matrix, GEOSeriesMatrixClient


def test_matrix_url_builds_ncbi_bucket():
    assert matrix_url("GSE12345").endswith(
        "/geo/series/GSE12nnn/GSE12345/matrix/GSE12345_series_matrix.txt.gz"
    )


def test_matrix_url_rejects_non_series_accession():
    with pytest.raises(ValueError):
        matrix_url("GPL570")


def test_inspect_matrix_extracts_sample_metadata_without_group_guessing(tmp_path):
    raw = (
        '!Series_title\t"Hair follicle study"\n'
        '!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
        '!Sample_title\t"Pigmented follicle"\t"White follicle"\n'
        '!Sample_characteristics_ch1\t"tissue: follicle"\t"tissue: follicle"\n'
        '!Sample_characteristics_ch1\t"phenotype: pigmented"\t"phenotype: white"\n'
        '!series_matrix_table_begin\n'
        '"ID_REF"\t"GSM1"\t"GSM2"\n'
        '"probe1"\t"5.2"\t"3.1"\n'
        '"probe2"\t"4.0"\t"2.2"\n'
        '!series_matrix_table_end\n'
    )
    path = tmp_path / "GSE12345_series_matrix.txt.gz"
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(raw)
    result = inspect_series_matrix(path)
    assert result["sample_count"] == 2
    assert result["probe_or_feature_rows"] == 2
    assert result["expression_sample_columns"] == 2
    assert result["samples"][1]["title"] == "White follicle"
    assert result["samples"][1]["characteristics_ch1_2"] == "phenotype: white"
    assert result["phenotype_labels_inferred"] is False


def test_download_rejects_invalid_gzip(tmp_path):
    class Response:
        content = b"not gzip"
        def raise_for_status(self):
            pass
    class Session:
        def get(self, *args, **kwargs):
            return Response()
    client = GEOSeriesMatrixClient()
    client.session = Session()
    with pytest.raises(ValueError):
        client.download("GSE12345", tmp_path)
