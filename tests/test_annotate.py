from hairrepigment.annotate import annotate_paper

def test_keyword_tags_are_added():
    result = annotate_paper({"pmid": "1", "title": "MITF and melanogenesis",
                             "abstract": "Oxidative stress in hair follicles."})
    assert "genetics" in result["discovery_tags"]
    assert "melanogenesis" in result["discovery_tags"]
    assert "oxidative_stress" in result["discovery_tags"]
