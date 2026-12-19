from pathlib import Path
import json

DISCLAIMER = ("> **Important:** This is an exploratory literature-prioritization report, "
              "not medical advice or proof of efficacy. Scores are heuristic and depend "
              "on human-entered evidence. Verify each cited paper and assess study quality.")

def write_json(data: dict, path: str | Path) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")

def render_markdown(data: dict) -> str:
    lines = ["# HairRepigment AI — Evidence report", "", DISCLAIMER, "",
             f"Collected papers: **{data.get('paper_count', 0)}**", "",
             "## Ranked research targets", ""]
    ranked = data.get("ranked_targets", [])
    if not ranked:
        lines.append("No curated evidence entries were supplied; no targets can be ranked.")
    for i, item in enumerate(ranked, 1):
        lines += [f"### {i}. {item['target']}",
                  f"- Heuristic score: **{item['score']}**",
                  f"- Supporting entries: {item['supporting_count']}",
                  f"- Contradicting entries: {item['contradicting_count']}",
                  f"- Context entries: {item['context_count']}", ""]
        for ev in item["evidence"]:
            lines.append(f"- **{ev['direction']}** ({ev['evidence_level']}): {ev['claim']} "
                         f"[PMID {ev['pmid']}](https://pubmed.ncbi.nlm.nih.gov/{ev['pmid']}/)")
            if ev.get("note"):
                lines.append(f"  - Note: {ev['note']}")
        lines.append("")
    lines += ["## Interpretation limits", "",
              "- Keyword tags may produce false positives or miss relevant papers.",
              "- Human-curated claims are not independently verified by this software.",
              "- Scores ignore sample size, bias, replication, cohort overlap and effect size.",
              "- In-vitro or animal findings do not establish benefit in humans.",
              "- No treatment recommendation can be inferred from this report.", ""]
    return "\n".join(lines)

def write_markdown(data: dict, path: str | Path) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(render_markdown(data), encoding="utf-8")
