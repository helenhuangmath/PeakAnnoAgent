# Agent Design

PeakAnnoAgent has two layers in one Python package. Claude plans and interprets. A deterministic analysis engine (`peakannoagent.engine`) computes.

```
User: peaks + genome + known biology (+ GMT signatures, RNA-seq DE table)
        │
   ┌────▼──────────────────────────────────────────────┐
   │ Agent loop (peakannoagent/agent.py)               │
   │ Claude: plan → call tool → read result → adapt    │
   │ deterministic fallback: run_pipeline()            │
   └────┬──────────────────────────────────────────────┘
        │ tools (peakannoagent/tools.py), each result → evidence id E1, E2, …
        ├── Engine (peakannoagent/engine, in-process; dict in, dict out)
        │     peak_qc · annotate_peaks · enrich_pathways (MSigDB/KEGG/custom, with networks)
        │     find_motifs (HOMER, if installed)
        ├── Python: integrate_rnaseq · check_expectations · inspect_table
        ├── Companion programs (subprocess, optional): network_viz (SimpNetworkViz) · pathway_consensus (PathwayAgent)
        └── Network: chipatlas_submit/collect · chipatlas_target_genes · search_literature (Europe PMC)
                     · search_geo (NCBI)
        │
   report.py → <prefix>_report.html (citations verified against the evidence store)
        │
   ┌────▼──────────────────────────────────────────────┐
   │ Web app (web.py, Flask)                           │
   │ form → background run → live log → report         │
   │ search.py: RunIndex over every table and summary  │
   │ chat.py: Claude + read-only tools over the run    │
   └───────────────────────────────────────────────────┘
```

## Why this split

- **Reproducible statistics.** Every number comes from Python code with recorded versions.
  The model chooses parameters and interprets the results; it never does arithmetic.
- **One tool contract, three front ends.** The same tool registry backs:
  - the Claude API loop (`peakanno-agent run`)
  - the fixed pipeline (`--no-llm`)
  - an MCP server (`python -m peakannoagent.mcp_server`), so Claude Code or another MCP client can
    drive the analysis interactively
- **The engine stays a normal R package.** `scripts/peak_agent.R` still works on its own for HPC runs.

## Agent loop

- The loop uses the Claude Messages API: model `claude-opus-5-5`, adaptive thinking, effort `high`, and
  server-side refusal fallback.
- The system prompt is stable. Run-specific details and the biology go in the first user turn, so the
  prompt cache stays warm across turns.
- Every tool schema has a `rationale` field. The model's reason for each step is logged in the report's
  analysis log.
- Parallel tool calls run in order, and their results return in a single user message.
- `write_report` ends the run. Unknown citations are returned to the model once for correction.
- Turn budget: `--max-turns`, default 40. Near the limit the model is told to finish.

## Extending

To add a tool:

1. If it computes in the analysis engine, write the function in `peakannoagent/engine/` and add it to
   the `TOOLS` dictionary in `peakannoagent/engine/__init__.py`, so that `Engine.run(name, params)`
   reaches it.
2. Add a `Tool(...)` entry with a handler in `peakannoagent/tools.py`.
3. Optionally, give it a section in `report.TOOL_SECTIONS` and a sentence in `report.methods_text`.

The handler must return `_record(...)`, so the result gets an evidence id. The agent, the MCP server, and
the report then pick up the new tool automatically.

## Web layer

`peakanno-agent web` wraps the same `execute()` call. Each submitted run gets a directory under
`--runs-dir`; `execute` runs in a thread and its log callback feeds `status.json`, which the run page
polls. After the run, two things are built from the saved `<prefix>_evidence.json` and manifest, so
they also work for runs made on the command line or on another machine (table paths are resolved
by file name under the run's `results/`):

- `search.RunIndex` flattens the run into records (gene, peak, pathway, module, motif, regulator,
  expression, control, paper, dataset, hypothesis, section, result). Every record carries the evidence
  id it came from, so a hit opens its card in the report.
- `chat.ChatSession` holds a conversation with Claude whose system prompt is the run context
  (config, biology, narrative, compact summary of every result) and whose tools are read-only:
  `search_run`, `gene_lookup`, `inspect_table`, `search_literature`, `search_geo`. Answers go through
  the same citation check as the report. The transcript is saved as `<prefix>_chat.json`.

## Ideas not built yet

- Peak-to-gene linking beyond nearest gene: ABC / ENCODE-rE2G, Hi-C/TADs, eQTLs
- Differential binding (DiffBind/csaw) for multi-condition designs
- Variant layers (GWAS Catalog overlap, motifbreakR, AlphaGenome) for human peaks
- Footprinting (TOBIAS) for ATAC-seq when BAMs are available
- Streaming chat answers and a per-run multi-user queue in the web app
