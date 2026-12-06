"""Data for the interactive pathway explorer (static/explore.js): the significant terms of an
enrich_pathways result and its enrichment-map networks. The web page serves it as JSON, the
self-contained report inlines it together with the script."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Callable, Dict, List, Optional

from .engine.common import DEFAULT_PALETTE, Palette, resolve_palette
from .engine.figures import COLLECTION_LABELS, wrap_label
from .evidence import Evidence

def _label(term) -> str:
    """Readable name of a term: GOBP_T_CELL_ACTIVATION -> "T cell activation"."""
    return wrap_label(str(term or ""), 10 ** 6)


ENRICH_COLS = ("method", "group", "term_id", "term", "gene_ratio", "padj", "count", "genes")
NODE_COLS = ("term", "module", "module_label", "padj", "count", "groups", "genes", "x", "y")
STATIC = Path(__file__).resolve().parent / "static"


def _padj(row: dict) -> float:
    try:
        return float(row.get("padj"))
    except (TypeError, ValueError):
        return 1.0


def explore_data(ev: Evidence, table: Callable[[str], List[dict]], max_terms_per_set: int = 60,
                 palette: Optional[str] = None) -> dict:
    """`table(name)` returns the rows of one of `ev.tables`. Keeps the top terms per method and
    peak group (by adjusted p) and every network's nodes and edges. The enrichment table holds
    every tested term, so the cutoff of the run and the number of terms that pass it are sent
    along: the explorer shows significant terms only unless the reader asks for the rest.
    `palette` is the run's figure palette, so the interactive colours match the PDFs."""
    try:
        cutoff = float(ev.params.get("padj") or 0.05)
    except (TypeError, ValueError):
        cutoff = 0.05
    try:
        colours = Palette(resolve_palette(palette)).colors(10)
    except ValueError:
        colours = Palette(DEFAULT_PALETTE).colors(10)
    enrich: List[dict] = []
    n_sig: Dict[str, int] = {}
    if "enrichment" in ev.tables:
        by_set: Dict[tuple, List[dict]] = {}
        for r in table("enrichment"):
            by_set.setdefault((r.get("method"), r.get("group")), []).append(r)
        for (method, group), rows in by_set.items():
            rows.sort(key=_padj)
            n_sig[f"{method}|{group}"] = sum(_padj(r) <= cutoff for r in rows)
            enrich.extend(dict({k: r.get(k) for k in ENRICH_COLS if k in r}, label=_label(r.get("term")))
                          for r in rows[:max_terms_per_set])
    networks: Dict[str, dict] = {}
    for name in ev.tables:
        if name.startswith("network_nodes_"):
            key = name[len("network_nodes_"):]
            nodes = [dict({k: r.get(k) for k in NODE_COLS if k in r}, label=_label(r.get("term")),
                          module_title=_label(r.get("module_label"))) for r in table(name)]
            edges = table(f"network_edges_{key}") if f"network_edges_{key}" in ev.tables else []
            if nodes:
                networks[key] = {"nodes": nodes,
                                 "edges": [{"from": e.get("from"), "to": e.get("to"), "jaccard": e.get("jaccard")} for e in edges]}
    return {"evidence": ev.id, "enrichment": enrich, "networks": networks, "padj_cutoff": cutoff,
            "n_significant": n_sig, "palette": colours, "collections": COLLECTION_LABELS}


def has_explore(ev: Evidence) -> bool:
    return ev.tool == "enrich_pathways" and ev.status == "ok" and bool(ev.tables)


def explore_js() -> str:
    return (STATIC / "explore.js").read_text()


def inline_json(data: dict) -> str:
    """JSON safe to embed inside a <script type="application/json"> element."""
    return json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
