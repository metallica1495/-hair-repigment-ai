from hairrepigment.discovery import enrich_paper

def test_repigmentation_is_separated_from_prevention():
    repigment = enrich_paper({"title": "Hair repigmentation and MITF",
                              "abstract": "Restoration of pigment in gray hair."})
    prevention = enrich_paper({"title": "Factors associated with premature hair greying",
                               "abstract": "Oxidative stress and IRF4 are discussed."})
    assert repigment["phenotype_focus"] == "repigmentation_signal"
    assert prevention["phenotype_focus"] == "prevention_or_association"
    assert "MITF" in repigment["candidate_gene_mentions"]
    assert "IRF4" in prevention["candidate_gene_mentions"]

def test_mechanism_is_not_called_repigmentation():
    result = enrich_paper({"title": "Melanocyte biology in hair follicles",
                           "abstract": "MITF and melanogenesis are reviewed."})
    assert result["phenotype_focus"] == "follicle_pigmentation_mechanism"
