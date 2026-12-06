"""Compare finished runs side by side: where the peaks of each sample fall (one stacked bar per
sample) and which pathways each sample is enriched for (one dot-plot panel per sample).

Reads the tables that `peakanno-agent run` or `peakanno-agent annotate` wrote; nothing is
recomputed, so runs made with different settings are compared as they are."""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from .engine import figures
from .engine.annotate import _feature_rank
from .engine.common import _previews, file_tag, read_tsv, set_palette, write_tsv


def parse_runs(specs: Sequence[str]) -> Dict[str, Path]:
    """`NAME=DIR` (or just `DIR`, named after the folder) -> {name: folder}, in the order given."""
    runs: Dict[str, Path] = {}
    for spec in specs:
        name, sep, path = spec.partition("=")
        if not sep:
            name, path = "", spec
        folder = Path(path).expanduser().resolve()
        if not folder.is_dir():
            raise FileNotFoundError(f"Run folder not found: {folder}")
        name = name.strip() or (folder.parent.name if folder.name == "results" else folder.name)
        if name in runs:
            raise ValueError(f"Two runs are named '{name}'. Give each its own name: NAME=DIR.")
        runs[name] = folder
    if len(runs) < 2:
        raise ValueError("Give at least two runs to compare (NAME=DIR NAME=DIR ...).")
    return runs


def _find(folder: Path, suffix: str) -> List[Path]:
    """Result tables of a run: in the folder itself or in its results/ subfolder."""
    hits = sorted(folder.glob(f"*{suffix}")) + sorted((folder / "results").glob(f"*{suffix}"))
    return [p for p in hits if p.is_file()]


def feature_tables(runs: Dict[str, Path]) -> Dict[str, List[dict]]:
    out = {}
    for name, folder in runs.items():
        files = _find(folder, "_feature_distribution.tsv")
        if not files:
            raise FileNotFoundError(f"No *_feature_distribution.tsv in {folder} (run '{name}'): annotate the peaks first.")
        out[name] = [{"Annotation": r["Annotation"], "Freq": int(float(r["Freq"])), "Pct": float(r["Pct"])}
                     for r in read_tsv(files[0])]
    return out


def enrichment_rows(runs: Dict[str, Path], group: str, padj: float) -> Tuple[List[dict], List[str]]:
    """Significant terms of every run for one peak group; the run name takes the place of the group.
    A term tested twice in a run (two enrichment steps) keeps its smaller adjusted p."""
    rows: List[dict] = []
    notes: List[str] = []
    for name, folder in runs.items():
        best: Dict[tuple, dict] = {}
        files = _find(folder, "_enrichment.tsv")
        if not files:
            notes.append(f"{name}: no enrichment table, so it is absent from the pathway comparison.")
        for path in files:
            for r in read_tsv(path):
                try:
                    p, count = float(r["padj"]), int(float(r["count"]))
                except (KeyError, ValueError, TypeError):
                    continue
                if r.get("group") != group or p > padj:
                    continue
                key = (r["method"], r["term"])
                if key not in best or p < best[key]["padj"]:
                    best[key] = {"method": r["method"], "group": name, "term": r["term"], "padj": p, "count": count,
                                 "gene_ratio": r.get("gene_ratio", ""), "genes": r.get("genes", "")}
        if files and not best:
            notes.append(f"{name}: no term at padj <= {padj} for the '{group}' peak group.")
        rows.extend(best.values())
    return rows, notes


def compare_runs(runs: Dict[str, Path], out_dir, prefix: str = "compare", group: str = "all", padj: float = 0.05,
                 top: int = 8, methods: Optional[Sequence[str]] = None, palette: Optional[str] = None) -> dict:
    """Write the comparison tables and figures (vector PDFs, with PNG copies in `.preview/` for
    slides). Returns {'figures', 'tables', 'notes'}."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    set_palette(palette)
    token = _previews.set(True)
    try:
        return _compare(runs, out_dir, prefix, group, padj, top, methods)
    finally:
        _previews.reset(token)


def _compare(runs, out_dir: Path, prefix, group, padj, top, methods) -> dict:
    tabs = feature_tables(runs)
    features = sorted({r["Annotation"] for tab in tabs.values() for r in tab}, key=_feature_rank)
    names = list(runs)
    pct = {n: {r["Annotation"]: r["Pct"] for r in tabs[n]} for n in names}
    n_peaks = {n: sum(r["Freq"] for r in tabs[n]) for n in names}
    figs, tables = {}, {}
    tables["features"] = write_tsv(out_dir / f"{prefix}_feature_comparison.tsv", ["Annotation"] + names,
                                   [[f] + [pct[n].get(f, 0.0) for n in names] for f in features])
    figs["features"] = figures.feature_comparison(features, pct, n_peaks, out_dir, f"{prefix}_feature_comparison")

    rows, notes = enrichment_rows(runs, group, padj)
    wanted = list(methods) if methods else list(dict.fromkeys(r["method"] for r in rows))
    if rows:
        cols = ("method", "run", "term", "padj", "count", "gene_ratio", "genes")
        tables["pathways"] = write_tsv(out_dir / f"{prefix}_pathway_comparison.tsv", cols,
                                       [[r["method"], r["group"], r["term"], r["padj"], r["count"], r["gene_ratio"],
                                         r["genes"]] for r in sorted(rows, key=lambda r: (r["method"], r["term"], r["group"]))])
    for method in wanted:
        sub = [r for r in rows if r["method"] == method]
        if not sub:
            notes.append(f"{method}: no significant term in any run.")
            continue
        # every run keeps its panel, in the order given, also when it has no term of its own on top
        sub.sort(key=lambda r: names.index(r["group"]))
        figs[f"pathways_{method}"] = figures.dotplot(sub, f"{figures.collection_label(method)}: {group} peaks, by run", out_dir,
                                                     f"{prefix}_pathway_comparison_{file_tag(method)}", top,
                                                     padj_cutoff=padj)
    return {"runs": {n: str(p) for n, p in runs.items()}, "n_peaks": n_peaks, "figures": figs, "tables": tables,
            "notes": notes}
