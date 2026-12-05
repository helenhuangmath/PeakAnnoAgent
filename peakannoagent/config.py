"""Run configuration: the peak file, genome, and the user's known biology."""

from __future__ import annotations

import json
import os
import re
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import List, Optional

SUPPORTED_GENOMES = ("mm10", "mm39", "hg38", "hg19")
GENOME_ALIASES = {"mouse": "mm10", "human": "hg38", "grcm38": "mm10", "grch38": "hg38",
                  "grcm39": "mm39", "grch37": "hg19"}
ORGANISM = {"mm10": "Mus musculus", "mm39": "Mus musculus", "hg38": "Homo sapiens", "hg19": "Homo sapiens"}
DEFAULT_MODEL = "claude-opus-5-5"

# Gene models peaks are annotated against (see engine/reference.py).
REFERENCES = {"gencode": "GENCODE basic (default; pinned release per build, downloaded once)",
              "refseq": "NCBI RefSeq (downloaded once)",
              "ucsc": "UCSC knownGene (downloaded once)"}

# Histone marks that form broad domains: summit-centred motif scans are not meaningful.
BROAD_MARKS = ("h3k27me3", "h3k9me3", "h3k36me3", "h3k79me2", "h4k20me1")


def normalize_genome(genome: str) -> str:
    g = GENOME_ALIASES.get(genome.lower(), genome.lower())
    if g not in SUPPORTED_GENOMES:
        raise ValueError(f"Unsupported genome '{genome}'. Choose one of {', '.join(SUPPORTED_GENOMES)}.")
    return g


def split_list(value) -> List[str]:
    if not value:
        return []
    if isinstance(value, (list, tuple)):
        return [str(v).strip() for v in value if str(v).strip()]
    return [v.strip() for v in re.split(r"[,;\s]+", str(value)) if v.strip()]


@dataclass
class BiologyContext:
    """What the user already knows. Free text plus structured hints the agent can act on."""

    description: str = ""
    assay: str = ""                      # e.g. "TF ChIP-seq", "ATAC-seq", "H3K27ac CUT&Tag"
    target: str = ""                     # ChIPped TF or histone mark
    cell_type: str = ""
    condition: str = ""                  # treatment / comparison, e.g. "LCMV clone 13 d30 vs Arm"
    expected_genes: List[str] = field(default_factory=list)
    expected_tfs: List[str] = field(default_factory=list)
    custom_gmt: Optional[str] = None     # user signatures (GMT) to test alongside MSigDB
    rnaseq: Optional[str] = None         # differential-expression table to integrate

    @property
    def is_broad_mark(self) -> bool:
        text = f"{self.target} {self.assay}".lower()
        return any(m in text for m in BROAD_MARKS)

    @property
    def is_tf_assay(self) -> bool:
        text = f"{self.assay} {self.target}".lower()
        return bool(self.target) and not self.is_broad_mark and not re.search(r"h[2-4]k|h2a|atac|dnase", text)

    def is_empty(self) -> bool:
        return not any([self.description, self.assay, self.target, self.cell_type, self.condition,
                        self.expected_genes, self.expected_tfs])


WINDOW_DEFAULTS = {"promoter_upstream": 2000, "promoter_downstream": 500, "downstream_bp": 300,
                   "distal_max_distance": 100000}


@dataclass
class RunConfig:
    peaks: str
    genome: str
    out_dir: str
    prefix: str = "run"
    biology: BiologyContext = field(default_factory=BiologyContext)
    blacklist: Optional[str] = None
    reference: str = "gencode"           # gencode | gencode:<release> | refseq | ucsc
    gtf: Optional[str] = None            # a GTF file (GENCODE, Ensembl, RefSeq, custom); overrides reference
    palette: str = "chippeakanno"        # figure colours: chippeakanno | npg | spectral | a Matplotlib colormap name
    keep_previews: bool = False          # keep results/.preview (PNG copies of the figures) after the report
    offline: bool = False                # skip ChIP-Atlas / literature / GEO
    use_llm: bool = True
    model: str = DEFAULT_MODEL
    effort: str = "high"
    max_turns: int = 40
    chipatlas_wait_min: float = 25.0
    # annotation windows given by the user (None: the default, or the agent's choice); fixed for the run
    promoter_upstream: Optional[int] = None
    promoter_downstream: Optional[int] = None
    downstream_bp: Optional[int] = None
    distal_max_distance: Optional[int] = None
    started_at: str = field(default_factory=lambda: datetime.now().isoformat(timespec="seconds"))

    def __post_init__(self):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", self.prefix):
            raise ValueError("Prefix must start with a letter or digit and contain only letters, digits, _, . or -.")
        if self.max_turns < 1 or self.chipatlas_wait_min < 0:
            raise ValueError("max_turns must be positive and chipatlas_wait_min must be non-negative.")
        self.genome = normalize_genome(self.genome)
        windows = self.fixed_windows()
        if windows:
            from .engine.annotate import check_windows
            check_windows(**{**WINDOW_DEFAULTS, **windows})
        self.peaks = str(Path(self.peaks).expanduser().resolve())
        self.out_dir = str(Path(self.out_dir).expanduser().resolve())
        if not Path(self.peaks).is_file():
            raise FileNotFoundError(f"Peak file not found: {self.peaks}")
        if self.blacklist:
            self.blacklist = str(Path(self.blacklist).expanduser().resolve())
            if not Path(self.blacklist).is_file():
                raise FileNotFoundError(f"Blacklist file not found: {self.blacklist}")
        self.reference = (self.reference or "gencode").strip()
        key = self.reference.lower()
        if not (key in REFERENCES or re.fullmatch(r"gencode[:._-]?v?m?\d+(lift37)?", key)):
            raise ValueError(f"Unknown reference '{self.reference}'. Choose gencode, gencode:<release> "
                             f"(e.g. gencode:v44, gencode:vM25), refseq or ucsc, or pass a GTF file.")
        from .engine import resolve_palette
        self.palette = resolve_palette(self.palette)
        if self.gtf:
            self.gtf = str(Path(self.gtf).expanduser().resolve())
            if not Path(self.gtf).is_file():
                raise FileNotFoundError(f"GTF file not found: {self.gtf}")
            if not re.search(r"\.(gtf|gff2?)(\.gz)?$", self.gtf, re.I):
                raise ValueError("The annotation file must be a GTF (.gtf or .gtf.gz).")
        for attr in ("custom_gmt", "rnaseq"):
            value = getattr(self.biology, attr)
            if value:
                path = Path(value).expanduser().resolve()
                if not path.is_file():
                    raise FileNotFoundError(f"{attr} file not found: {path}")
                setattr(self.biology, attr, str(path))

    def fixed_windows(self) -> dict:
        """The annotation windows the user set, as ints (empty when none was set)."""
        return {k: int(getattr(self, k)) for k in WINDOW_DEFAULTS if getattr(self, k) is not None}

    @property
    def organism(self) -> str:
        return ORGANISM[self.genome]

    def to_dict(self) -> dict:
        return asdict(self)


def load_biology_file(path: str) -> dict:
    """A biology file is JSON (structured fields) or any text/markdown (free description)."""
    text = Path(path).expanduser().read_text()
    if path.lower().endswith(".json"):
        data = json.loads(text)
        if not isinstance(data, dict):
            raise ValueError("Biology JSON must be an object.")
        return data
    return {"description": text.strip()}


def build_biology(file_fields: dict, **overrides) -> BiologyContext:
    merged = dict(file_fields)
    for key, value in overrides.items():
        if value not in (None, "", []):
            merged[key] = value
    known = set(BiologyContext.__dataclass_fields__)
    unknown = set(merged) - known
    if unknown:
        raise ValueError(f"Unknown biology field(s): {', '.join(sorted(unknown))}")
    merged["expected_genes"] = split_list(merged.get("expected_genes"))
    merged["expected_tfs"] = split_list(merged.get("expected_tfs"))
    return BiologyContext(**merged)


def anthropic_credentials() -> Optional[str]:
    """Where the Anthropic SDK will find credentials, or None. It looks, in this order, at
    ANTHROPIC_API_KEY, ANTHROPIC_AUTH_TOKEN, a login profile written by `ant auth login`
    (browser sign-in, no key to copy) and Workload Identity Federation variables."""
    if os.environ.get("ANTHROPIC_API_KEY"):
        return "API key (ANTHROPIC_API_KEY)"
    if os.environ.get("ANTHROPIC_AUTH_TOKEN"):
        return "token (ANTHROPIC_AUTH_TOKEN)"
    root = Path(os.environ.get("ANTHROPIC_CONFIG_DIR") or Path.home() / ".config" / "anthropic")
    if os.name == "nt" and not os.environ.get("ANTHROPIC_CONFIG_DIR") and os.environ.get("APPDATA"):
        root = Path(os.environ["APPDATA"]) / "Anthropic"
    try:
        if any((root / "credentials").glob("*.json")):
            return "sign-in profile (ant auth login)"
    except OSError:
        pass
    if os.environ.get("ANTHROPIC_FEDERATION_RULE_ID") and os.environ.get("ANTHROPIC_ORGANIZATION_ID"):
        return "workload identity federation"
    return None


CREDENTIALS_HELP = ("Sign in with the browser: run `peakanno-agent login` in a terminal, or click "
                    "\"Sign in with Claude\" in the web app (no key to copy; needs a Claude Console account). "
                    "Or set ANTHROPIC_API_KEY (keys are created at platform.claude.com/settings/keys) and "
                    "restart this program.")
SIGNIN_EXPIRED_HELP = ("The Claude API did not accept the stored credentials; a browser sign-in runs out after "
                       "some weeks. Sign in again (`peakanno-agent login`, or \"Sign in with Claude\" in the web "
                       "app). If ANTHROPIC_API_KEY is set, that key is the one being refused.")


def describe_api_error(err: Exception) -> str:
    """One line for a failed Claude API call; a refused credential gets the way to fix it."""
    if type(err).__name__ in ("AuthenticationError", "PermissionDeniedError") or getattr(err, "status_code", None) == 401:
        return f"{type(err).__name__}: {SIGNIN_EXPIRED_HELP}"
    return f"{type(err).__name__}: {err}"
