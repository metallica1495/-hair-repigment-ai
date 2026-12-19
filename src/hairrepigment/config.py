import json
from pathlib import Path

def load_query_config(path: str | Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data.get("queries"), list) or not data["queries"]:
        raise ValueError("Config must contain a non-empty 'queries' array.")
    data.setdefault("retmax_per_query", 100)
    return data
