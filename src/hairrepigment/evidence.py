from collections import defaultdict

LEVEL_WEIGHTS = {"human": 5, "animal": 3, "in_vitro": 2,
                 "in_silico": 1, "review": 1, "unknown": 0}
DIRECTIONS = {"supports", "contradicts", "context"}
LEVELS = set(LEVEL_WEIGHTS)
PHENOTYPE_FOCI = {"repigmentation", "prevention", "mechanism", "unclear"}

def validate_evidence(entries: list[dict], known_pmids: set[str]) -> list[dict]:
    valid, errors = [], []
    for index, item in enumerate(entries):
        missing = [k for k in ("target", "claim", "pmid") if not item.get(k)]
        if missing:
            errors.append(f"Entry {index}: missing {', '.join(missing)}")
            continue
        direction = item.get("direction", "supports")
        level = item.get("evidence_level", "unknown")
        phenotype = item.get("phenotype_focus")
        if direction not in DIRECTIONS:
            errors.append(f"Entry {index}: invalid direction '{direction}'")
            continue
        if level not in LEVELS:
            errors.append(f"Entry {index}: invalid evidence_level '{level}'")
            continue
        if phenotype is not None and phenotype not in PHENOTYPE_FOCI:
            errors.append(f"Entry {index}: invalid phenotype_focus '{phenotype}'")
            continue
        pmid = str(item["pmid"])
        if pmid not in known_pmids:
            errors.append(f"Entry {index}: PMID {pmid} is not in collected papers")
            continue
        valid.append({**item, "pmid": pmid, "direction": direction,
                      "evidence_level": level})
    if errors:
        raise ValueError("Evidence validation failed:\\n- " + "\\n- ".join(errors))
    return valid

def rank_targets(entries: list[dict]) -> list[dict]:
    grouped = defaultdict(list)
    for entry in entries:
        grouped[entry["target"]].append(entry)
    ranked = []
    for target, items in grouped.items():
        score = sum(LEVEL_WEIGHTS[x["evidence_level"]] *
                    (1 if x["direction"] == "supports" else
                     -1 if x["direction"] == "contradicts" else 0)
                    for x in items)
        ranked.append({
            "target": target, "score": score,
            "supporting_count": sum(x["direction"] == "supports" for x in items),
            "contradicting_count": sum(x["direction"] == "contradicts" for x in items),
            "context_count": sum(x["direction"] == "context" for x in items),
            "repigmentation_count": sum(x.get("phenotype_focus") == "repigmentation" for x in items),
            "prevention_count": sum(x.get("phenotype_focus") == "prevention" for x in items),
            "mechanism_count": sum(x.get("phenotype_focus") == "mechanism" for x in items),
            "evidence": items
        })
    return sorted(ranked, key=lambda x: (-x["score"], x["target"].lower()))
