"""Transparent, conservative literature annotation; never treats keyword hits as proof."""
import re

TARGETS = {
    "MITF": ["MITF", "microphthalmia-associated transcription factor"],
    "TYR": ["TYR", "tyrosinase"],
    "TYRP1": ["TYRP1", "tyrosinase-related protein 1"],
    "DCT": ["DCT", "dopachrome tautomerase", "TYRP2"],
    "KIT": ["KIT", "c-kit", "KIT receptor"],
    "KITLG": ["KITLG", "stem cell factor", "SCF"],
    "WNT_BETA_CATENIN": ["WNT", "beta-catenin", "β-catenin", "CTNNB1"],
    "EDN1_EDNRB": ["EDN1", "endothelin-1", "EDNRB", "endothelin receptor B"],
    "BCL2": ["BCL2", "B-cell lymphoma 2"],
    "MC1R": ["MC1R", "melanocortin 1 receptor"],
    "IRF4": ["IRF4", "interferon regulatory factor 4"],
    "SOX10": ["SOX10"],
    "PAX3": ["PAX3"],
    "TP53": ["TP53", "p53"],
    "NRF2_NFE2L2": ["NRF2", "NFE2L2"],
}
PATHWAYS = {
    "melanogenesis": ["melanogenesis", "melanin synthesis", "tyrosinase activity"],
    "melanocyte_stem_cell_maintenance": ["melanocyte stem cell", "melanocyte stem cells"],
    "wnt_beta_catenin": ["wnt", "beta-catenin", "β-catenin"],
    "kit_kitlg": ["kitlg", "stem cell factor", "kit receptor"],
    "oxidative_stress": ["oxidative stress", "reactive oxygen species", "oxidative damage"],
    "senescence_dna_damage": ["senescence", "dna damage", "cellular senescence"],
    "follicular_niche": ["hair follicle niche", "dermal papilla", "bulge region"],
    "retinoid_signaling": ["retinoic acid receptor", "rar", "rxr", "retinoid"],
}
REPIGMENTATION_TERMS = [
    "repigmentation", "re-pigmentation", "regain.*pigment", "reversal of.*gray",
    "reversal of.*grey", "gray hair.*(darken|pigment)", "grey hair.*(darken|pigment)",
    "pigment restoration", "restoration of.*pigment"
]
PREVENTION_TERMS = [
    "prevent.*(graying|greying)", "delay.*(graying|greying)",
    "premature.*(graying|greying)", "risk factor.*(graying|greying)",
    "associated with.*(gray|grey) hair"
]

def _has(text, terms):
    return any(re.search(term, text, flags=re.I) for term in terms)

def enrich_paper(paper):
    text = f"{paper.get('title', '')} {paper.get('abstract', '')}"
    lower = text.lower()
    genes = [symbol for symbol, aliases in TARGETS.items()
             if any(re.search(r"(?<![A-Za-z0-9])" + re.escape(alias.lower()) +
                              r"(?![A-Za-z0-9])", lower) for alias in aliases)]
    pathways = [name for name, terms in PATHWAYS.items() if _has(lower, terms)]
    if _has(lower, REPIGMENTATION_TERMS):
        phenotype_focus = "repigmentation_signal"
    elif _has(lower, PREVENTION_TERMS):
        phenotype_focus = "prevention_or_association"
    elif "hair follicle" in lower and any(x in lower for x in ("pigment", "melanocyte", "melanin")):
        phenotype_focus = "follicle_pigmentation_mechanism"
    else:
        phenotype_focus = "unclear_or_general"
    return {**paper, "candidate_gene_mentions": genes,
            "candidate_pathway_mentions": pathways,
            "phenotype_focus": phenotype_focus,
            "annotation_warning": "Automated text matching only; verify in the source article."}
