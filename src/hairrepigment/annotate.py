"""Discovery annotations are candidate mentions, not validated scientific findings."""
from .discovery import enrich_paper

THEMES = {
    "melanocyte_stem_cells": ["melanocyte stem cell", "melanocyte stem cells", "stem cell niche"],
    "melanogenesis": ["melanogenesis", "melanin", "tyrosinase", "tyrp1", "dct"],
    "oxidative_stress": ["oxidative stress", "reactive oxygen species", "ros", "antioxidant"],
    "dna_damage_senescence": ["dna damage", "senescence", "p53", "apoptosis"],
    "genetics": ["gwas", "genome-wide", "irf4", "mitf", "polymorphism", "genetic"],
    "signaling_pathways": ["wnt", "kitlg", "scf", "kit receptor", "endothelin", "bcl2"],
    "immune_inflammation": ["inflammation", "immune", "interferon", "autoimmune"],
    "follicle_niche": ["hair follicle", "dermal papilla", "bulge", "hair cycle"]
}

def annotate_paper(paper: dict) -> dict:
    haystack = f"{paper.get('title', '')} {paper.get('abstract', '')}".lower()
    tags = [theme for theme, terms in THEMES.items()
            if any(term in haystack for term in terms)]
    return {**enrich_paper(paper), "discovery_tags": tags,
            "tagging_method": "keyword_match_for_discovery_only"}
