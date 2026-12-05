# Demo runs

Two finished runs of the bundled example (`peakannoagent/examples/example_tex_peaks_mm10.bed`, 351 peaks).

| Folder | How it was made |
|---|---|
| `without_agent/` | `peakanno-agent run --no-llm` with the current Python engine. The version is in `tex_manifest.json`. |
| `with_agent/` | Agent run made with version 1.0.2, when the analysis ran in R (ChIPpeakAnno, clusterProfiler, monaLisa). It has not been regenerated. Its file names, motif backend and Methods text differ from current output. |

The two runs therefore differ in the engine as well as in the agent. Re-run the with-agent example
before using its numbers.
