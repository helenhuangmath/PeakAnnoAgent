"""Known-motif enrichment with HOMER (findMotifsGenome.pl), if it is installed."""
from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import List, Tuple

import numpy as np

from . import figures
from .common import SkipTool, read_tsv, write_tsv
from .peaks import Peaks

HOMER_TIMEOUT_SEC = int(os.environ.get("PEAKANNO_HOMER_TIMEOUT") or 6 * 3600)
HOMER_INSTALL = "install HOMER and its genome package (http://homer.ucsd.edu/homer/) so that findMotifsGenome.pl is on PATH"


def motif_tf_name(name: str) -> str:
    """"BATF(bZIP)/Th17-BATF-ChIP-Seq/Homer" -> "BATF"."""
    return re.split(r"[(/]", name, maxsplit=1)[0].strip()


def read_homer_known_results(path) -> List[dict]:
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]

    def pct(text: str) -> float:
        return float(text.replace("%", ""))
    p_col, q_col = header.index("P-value"), header.index("q-value (Benjamini)")
    out = []
    for r in rows:
        family = re.sub(r"^[^(]*\(([^)]*)\).*$", r"\1", r[0]) if "(" in r[0] else ""
        target, background = pct(r[6]), pct(r[8])
        out.append({"motif": r[0], "tf": motif_tf_name(r[0]), "family": family, "pct_target": target,
                    "pct_background": background,
                    "log2_enrichment": round(math.log2((target + 0.1) / (background + 0.1)), 3),
                    "pvalue": float(r[p_col]), "padj": float(r[q_col])})
    return out


def select_peaks(peaks: Peaks, max_peaks: int) -> Tuple[Peaks, str]:
    """The peaks handed to the motif scan, and the rule that chose them.

    - "all peaks": the set is not larger than `max_peaks`.
    - "top score": the `max_peaks` highest-scoring peaks (score = BED column 5). Ties are broken
      by file order; the chosen peaks are returned in file order.
    - "file order": the peaks carry no score, so the first `max_peaks` of the file are taken. For
      a coordinate-sorted file these are the peaks of the first chromosomes only.
    """
    max_peaks = int(max_peaks)
    if max_peaks < 1:
        raise ValueError("max_peaks must be at least 1.")
    if len(peaks) <= max_peaks:
        return peaks, "all peaks"
    if peaks.score is None:
        return peaks.subset(np.arange(max_peaks)), "file order"
    order = np.argsort(-np.asarray(peaks.score, dtype=float), kind="stable")[:max_peaks]
    return peaks.subset(np.sort(order)), "top score"


def run_motifs(peaks: Peaks, out_dir, prefix: str, genome: str = "mm10", size: int = 200, max_peaks: int = 5000,
               padj: float = 0.05, top: int = 25, threads: int = 4) -> dict:
    exe = shutil.which("findMotifsGenome.pl")
    if not exe:
        raise SkipTool(f"HOMER is not installed; motif enrichment was skipped ({HOMER_INSTALL}).")
    out_dir = Path(out_dir)
    homer_dir = out_dir / f"{prefix}_homer_motifs"
    homer_dir.mkdir(parents=True, exist_ok=True)
    n_input = len(peaks)
    peaks, selection = select_peaks(peaks, max_peaks)
    n = len(peaks)
    bed = homer_dir / "input_peaks.bed"
    with open(bed, "w") as handle:
        for i in range(n):
            handle.write(f"{peaks.chrom[i]}\t{peaks.start[i]}\t{peaks.end[i]}\t{peaks.ids[i]}\t.\t+\n")
    try:
        proc = subprocess.run([exe, str(bed), genome, str(homer_dir), "-size", str(size), "-p", str(threads),
                               "-nomotif"], capture_output=True, text=True, timeout=HOMER_TIMEOUT_SEC)
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"HOMER findMotifsGenome.pl did not finish within {HOMER_TIMEOUT_SEC // 60} minutes "
                           f"({n} peaks). Scan fewer peaks (max_peaks) or raise PEAKANNO_HOMER_TIMEOUT (seconds).")
    known = homer_dir / "knownResults.txt"
    if proc.returncode != 0 or not known.is_file():
        tail = "\n".join((proc.stderr or proc.stdout).strip().splitlines()[-15:])
        raise RuntimeError(f"HOMER findMotifsGenome.pl failed:\n{tail}")
    table = read_homer_known_results(known)
    cols = ("motif", "tf", "family", "pct_target", "pct_background", "log2_enrichment", "pvalue", "padj")
    table_path = write_tsv(out_dir / f"{prefix}_motifs_homer.tsv", cols, [[r[c] for c in cols] for r in table])
    sig = [r for r in table if r["padj"] <= padj and r["log2_enrichment"] > 0]
    figs, warnings, nominal = {}, [], None
    if selection == "file order":
        warnings.append(f"The peak file has no score column, so the first {n} of {n_input} peaks in file order "
                        f"were scanned; for a sorted file these come from the first chromosomes only.")
    if sig:
        figs["motifs"] = figures.motif_figure(sig[:min(top, 20)], "HOMER", out_dir, f"{prefix}_motifs_homer")
    else:
        warnings.append("No motif passed the adjusted p-value cutoff; top_nominal lists the best motifs by raw "
                        "p-value (not significant).")
        nominal = [{k: r[k] for k in ("tf", "log2_enrichment", "pvalue", "padj")}
                   for r in sorted((r for r in table if r["log2_enrichment"] > 0), key=lambda r: r["pvalue"])[:10]]
    return {"backend": "HOMER", "database": "HOMER known motifs", "n_sequences": n, "n_input_peaks": n_input,
            "selection": selection, "window_bp": size,
            "n_significant": len(sig),
            "top_motifs": [{k: r[k] for k in ("tf", "family", "pct_target", "pct_background", "log2_enrichment", "padj")}
                           for r in sig[:top]],
            "top_nominal": nominal, "warnings": warnings, "tables": {"motifs": table_path}, "figures": figs,
            "versions": {}}
