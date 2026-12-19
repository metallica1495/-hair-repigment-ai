from dataclasses import dataclass, asdict
from typing import Any

@dataclass
class Paper:
    pmid: str
    title: str = ""
    abstract: str = ""
    year: str = ""
    journal: str = ""
    doi: str = ""
    authors: str = ""
    pubmed_url: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
