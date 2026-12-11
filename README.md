# GeneWeaver — CRISPR Guide Search Engine

GeneWeaver is a Python application for CRISPR guide-RNA off-target style
protospacer search. It parses real FASTA genomes, scans both DNA strands
for guide matches with configurable PAM and mismatch tolerance, ranks
hits with an experimental scoring model, and exports CSV/JSON/HTML/PDF
reports. The default and verified backend is **CPU** (Numba-JIT engine
with a pure-Python fallback). Optional GPU (Numba CUDA) and Dask
backends run only when genuinely detected — otherwise the app says so
plainly.

> **Honesty note:** the off-target *score* is an internally designed
> heuristic for ranking candidates. It is **not** a medically validated
> biological prediction. GPU metrics are only ever displayed when a GPU
> backend genuinely executes; otherwise the app reports GPU as
> unavailable with the exact requirements.

## Environment audit

* **Python:** 3.14.6 — verified, unchanged.
* **GPU:** NVIDIA GeForce RTX 5050 Laptop GPU (8 GiB VRAM, compute
  capability 12.0) is present, but the GPU backend is **currently
  unavailable on this machine**: Windows Application Control (WDAC)
  blocks the `numba.cuda` native `_extras` DLL
  (`ImportError: DLL load failed while importing _extras`). The CPU
  numba-JIT engine is unaffected. `python -m geneware.cli gpu-status`
  reports the real probe result, and the UI hides the GPU option and
  says why. If the policy is relaxed or the DLLs are allow-listed, the
  same code path works unchanged (it was verified earlier on this
  machine).
* **CPU engine:** numba 0.68.1 JIT-compiles the scan kernel (no CUDA
  involved). If numba ever fails to import, the encoded pure-Python
  fallback is used automatically (~5x slower, identical results).

### Dependency compatibility (Python 3.14.6, Windows x64)

| Package      | Status | Notes |
|--------------|--------|-------|
| biopython    | 1.88   | `Bio.SeqIO` needs the documented AlignIO shim (WDAC blocks `Bio.Align._codonaligner`); FASTA parsing unaffected |
| numpy        | 2.5.4  | upgraded from 1.26.4 (no cp314 wheel) |
| textual      | 8.2.8  | terminal dashboard |
| reportlab    | 4.2.5  | PDF report export |
| dask         | 2024.12.1 | distributed CPU chunk processing |
| distributed  | 2024.12.1 | LocalCluster backend |
| numba        | 0.68.1 | CPU JIT engine verified; `numba.cuda` currently blocked by WDAC policy |
| nvidia-cuda-nvcc-cu12 / -nvrtc-cu12 / -runtime-cu12 | 12.8.x | CUDA libs auto-linked by `gpu.py` into a CUDA_HOME cache dir |
| cupy         | not installed | optional alternative GPU backend |
| pytest       | 8.3.3  | test runner |

## Project layout

```
geneware/
  __init__.py      package marker + version
  __main__.py      `python -m geneware` entry point
  fasta.py         FASTA parsing + validation + statistics (BioPython)
  chunking.py      memory-conscious genome chunker with coordinates
  aligner.py       CPU protospacer/PAM scanner — numba-JIT engine with
                   encoded IUPAC table + pure-Python fallback
  scoring.py       experimental off-target ranking score (heuristic-v1)
  alignment_view.py shared real-sequence alignment views for UI/reports
  gpu.py           GPU detection (numba.cuda / cupy) + CUDA kernel path
  dask_engine.py   Dask-distributed chunk processing + worker status
  pipeline.py      unified backend dispatcher + timed benchmarks
  benchmark.py     real timing/throughput/memory measurements
  reports.py       CSV / JSON / HTML / PDF report export
  app.py           Textual dashboard — 10 functional tabs
  cli.py           argparse CLI (parse/scan/bench/analyze/report/gpu-status)
  server.py        FastAPI backend + JSON API for the web workspace
  webapp.py        legacy Streamlit dashboard (`python -m geneware --streamlit`)
  static/          single-page web workspace (index.html, app.js, styles.css)
tests/             pytest suite (122 tests)
data/example.fasta small synthetic demo genome (test fixture)
data/bench_20mb.fasta 20 Mbp synthetic benchmark genome (3 records,
                   90 planted guide+PAM hits)
requirements.txt   pinned dependencies (+ optional GPU notes)
pytest.ini         pytest-asyncio configuration
```

## Implemented functionality

### Genome file management (`fasta.py`, Genome tab)
* BioPython `SeqIO` streaming parser; multi-record FASTA support.
* Record IDs, descriptions, lengths, per-record and aggregate GC%,
  base counts, ambiguous-base counts — all real measurements.
* IUPAC DNA validation; invalid characters raise `FastaParseError`
  (never silently dropped); uracil normalised to thymine with warning.
* Lazy per-record iteration for large files; clear error messages.

### CRISPR off-target analysis (`aligner.py`, `pipeline.py`)
* Guide validation (IUPAC alphabet, length bounds, U→T).
* Both-strand search: `+` direct, `-` via reverse complement.
* IUPAC-aware base compatibility; configurable PAM patterns
  (default `NGG`, Cas9 geometry, PAM-proximal to protospacer).
* Configurable max mismatches; mismatch positions recorded.
* 0-based half-open `[start, end)` coordinates on the plus strand.
* PAM footprint coordinates (`pam_start`/`pam_end`) are reported in
  plus-strand coordinates for both candidate strands.
* Every candidate stores the real `matched_sequence` (guide/candidate
  orientation), `genomic_sequence` (plus strand), and
  `ambiguous_positions` for compatible IUPAC ambiguity.
* `match_type` is `exact` only for an unambiguous zero-mismatch hit;
  all other hits are labelled `near`.
* Chunk-overlap deduplication (key: chr/start/end/strand) and
  deterministic candidate ordering for repeatable reports.
* PAM patterns are validated as non-empty, equal-length IUPAC strings;
  invalid characters and empty pattern lists raise `AlignError`.
* **Day-4 CPU engine:** bases are encoded to 4-bit IUPAC codes and the
  per-window scan runs as table lookups. When `numba` imports, an
  `@njit(nogil=True)` kernel counts mismatches with early exit at
  `max_mismatches+1`; only surviving windows are re-scored on CPU for
  exact IUPAC positions and PAM strings, so results are identical to
  the pure-Python path (verified by parity tests). Force the fallback
  with `GENEWEARE_ALIGNER_ENGINE=python` (useful for A/B benchmarks).
* **Overlap safety:** `validate_overlap` raises a clear `AlignError`
  when `overlap < len(guide)+pam_len` on multi-chunk records, so
  boundary-spanning matches can never be silently missed.

### Biological scoring (`scoring.py`, Scoring tab)
* Experimental heuristic `geneware-heuristic-v1`, clearly labelled as
  **not** a validated biological prediction:
  `score = 100 − 10·mismatches − 5·(mismatches in last 8 protospacer
  positions) − 15·(PAM incompatible) − 2·(compatible IUPAC-ambiguous
  positions)`, clamped to [0, 100].
* Seed-region (PAM-proximal) mismatches cost extra; compatible ambiguity
  lowers confidence without being counted as a mismatch. `score_breakdown`
  exposes every penalty component for the selected candidate and reports.

### GPU acceleration (`gpu.py`) — implemented, currently blocked by OS policy
* Real detection probe: `numba.cuda` first, `cupy` second; reports
  device name, total and free VRAM (`cuMemGetInfo`), and compute
  capability (RTX 5050, CC 12.0).
* `_ensure_cuda_home()` auto-provisions the CUDA libraries numba needs
  from the `nvidia-*-cu12` pip wheels (or respects a user-set
  `CUDA_HOME`/`CUDA_PATH` / CUDA toolkit).
* Real CUDA implementation via a single `@cuda.jit` kernel (one thread
  per window start, shared by both strands via forward/revcomp guide
  masks) compiled once per process. Window starts are `np.arange`
  ranges and only kernel-surviving windows are re-verified on CPU with
  the exact IUPAC/PAM semantics, so coordinates, mismatch positions,
  and scores are always consistent with the CPU path.
* The kernel encodes each base as a 4-bit IUPAC mask
  (`A=1,C=2,G=4,T=8`); a position mismatches iff the guide and window
  masks do not intersect — identical semantics to the CPU path,
  including ambiguous bases. GPU and CPU results were verified equal
  on randomized IUPAC sequences.
* `scan_with_fallback` returns a truthful `'gpu'`/`'cpu'` backend tag.
* GPU runs report a measured breakdown: host→device transfer time,
  kernel execution time (synchronised `cuda.synchronize()` per launch),
  device→host copy time, and free-VRAM delta via `cuMemGetInfo`
  (`gpu_timing` in analysis extras / benchmark `details`).
* **Current status on this machine:** the probe fails at
  `import numba.cuda` — WDAC blocks `numba/cuda/cudadrv/_extras.pyd`,
  so `gpu-status` reports `available: false` with the exact reason and
  requirements, the GPU option is omitted from the backend selectors,
  and `auto` resolves to Dask. The CUDA code path itself is intact and
  was verified earlier (kernel ~0.04 s, H2D ~1.0 s on the 20 Mbp
  benchmark — transfer-bound at that size).

### Dask processing (`dask_engine.py`, Dask tab)
* Genome split into `GenomeChunk`s; each chunk is an independent task
  submitted to a `distributed.LocalCluster` (processes or threads).
* **Day-4:** futures are submitted through a rolling window (~4 per
  worker) instead of all at once, bounding peak memory; chunks are
  produced lazily. `as_completed` progress tracking; per-task error
  capture (failed workers are counted and listed, never faked);
  `chunks_pending` is reported alongside completed/total.
* Results merged with the same `deduplicate` as sequential scan.
* `dask_status()` reports real worker/thread/memory measurements.
* Backend honestly reported as `dask-processes`, `dask-threads`, or
  `dask-external`. No distributed-GPU claims.

### Dashboard (`app.py`) — 10 sections, every control functional
1. **Overview** — live state from real app data only: loaded FASTA
   filename, record/base/GC/ambiguity statistics, last analysis
   (backend, candidate and match counts, elapsed time, processing
   method, guide), latest benchmark (backend, total seconds,
   throughput), and backend availability. Clear empty-state text when
   nothing has been loaded or run yet.
2. **Genome Files** — load FASTA or the bundled example, per-record
   table (ID, length, GC%, description), real aggregate statistics,
   clear parse-error messages.
3. **CRISPR Analysis** — guide spacer, PAM patterns, strand, max
   mismatches, require-PAM toggle, backend select (CPU/GPU/Dask/auto),
   worker count, worker-process toggle, Analyze and Cancel buttons.
   Live status line reports the running backend, completed/total
   chunks, and elapsed seconds; the progress bar tracks real chunk
   completion. Cancellation is cooperative — the scan stops at the
   next chunk boundary and the app stays usable.
4. **Alignment Results** — guide/PAM/settings summary, metrics line
   (sequences, bases, windows, matches, mismatches, method, elapsed),
   sortable DataTable with score/type/coordinates/strand/MM
   positions/ambiguity/PAM/matched sequence/guide, min-score,
   max-mismatch, chromosome, strand, PAM-compatibility, match-type and
   free-text search filters, click-row candidate detail with
   highlighted guide-vs-candidate alignment and score breakdown, and
   working quick CSV/JSON/HTML/PDF export of the current filtered
   view.
5. **Biological Scoring** — score formula explanation plus last-run
   score summary (count, mean, min, max, perfect matches).
6. **Processing Performance** — measured benchmark runner for
   cpu/gpu/dask backends, last-run panel (method, status, chunks
   done/total, elapsed, throughput, peak Python memory, candidates),
   and a table of every recorded benchmark.
7. **CPU/GPU Status** — real probes: CPU model/core counts/platform/
   Python version, GPU detection (backend, device, compute capability,
   VRAM, or the exact unavailability reason plus requirements),
   aligner engine selection, numba and dask availability, and what
   `auto` resolves to. Manual refresh re-probes live.
8. **Dask Processing** — real scheduler status (workers, threads,
   memory) plus one-click Dask analysis writing to the same results
   pipeline.
9. **Reports and Exports** — write CSV/JSON/HTML/PDF or a full bundle
   of the last analysis (or current filtered view) to the configured
   output directory.
10. **Settings** — chunk size, overlap, Dask workers, worker-process
    toggle, report output directory; validated on save.

### Benchmarking (`benchmark.py`, `pipeline.py`)
* `perf_counter_ns` timing split parse/align/total; `tracemalloc` peak
  Python memory (reported `n/a` when unavailable); bases/s and
  windows/s throughput; backend recorded in notes and in
  `BenchmarkResult.backend`.
* `run_analysis` also measures real peak Python memory per run
  (`extra["memory_peak_bytes"]`) and reports `chunks_total` /
  `chunks_completed` / `chunks_pending` for every backend.
* CPU-vs-GPU comparison only appears when both backends actually ran —
  never fabricated. CLI: `bench --backend cpu|gpu|dask|auto` or
  `bench --compare` (runs the identical workload on CPU, Dask, then
  GPU — each skipped with a printed reason when unavailable).
* `--backend auto` (CLI and dashboard) resolves to the best genuinely
  available backend at run time: GPU → Dask parallel CPU → sequential
  CPU; `result.backend`/`processing_method` always report what actually
  ran. On this machine `auto` currently resolves to Dask (GPU blocked
  by policy, see above).

#### Measured on this machine (20 Mbp synthetic genome, guide 20 nt,
max_mismatches=0, both strands, chunk_size=1 Mb, overlap=64)

| Backend | Align time | Throughput | Candidates |
|---------|-----------|------------|------------|
| CPU numba-JIT | 3.21 s | ~6.2 M bases/s | 90 |
| GPU numba-cuda (RTX 5050) † | 1.42 s | ~14.1 M bases/s | 90 |
| Dask processes (4 workers) | 6.37 s | ~3.1 M bases/s | 90 |
| CPU pure-Python fallback | ~27 s | ~0.7 M bases/s | 90 |

† GPU row measured when the CUDA path was usable; it is currently
blocked on this machine by the WDAC policy described above.

Measured via the web Performance Center (`/api/benchmark`) on
`data/bench_20mb.fasta`, guide `GAGTCCGAGCAGAAGAAGAA` (20 nt),
both strands, `max_mismatches=0`, chunk_size=1 Mb, overlap=64.
GPU row: kernel execution ~0.04 s, host→device ~1.02 s, device→host
~0.07 s (transfer-bound at this size); CPU and GPU candidate sets are
identical (signature-verified, 90 hits). Dask is *slower* than
sequential CPU at this input size — worker startup + chunk pickling
dominate; it pays off on larger inputs / more workers. Run
`bench --compare` for fresh numbers on any backend.

### Reports (`reports.py`)
* CSV (metadata columns plus ranked candidate details), JSON (full
  settings, timings, stats, score formula, and candidates), self-contained
  HTML (inline CSS, candidate summary plus expandable per-candidate
  metadata and highlighted alignments), and PDF via ReportLab.
* Every report embeds FASTA filename, guide, PAM configuration, strand
  and mismatch settings, processing backend/method, preprocess/scan/total
  times, sequence/candidate counts, score model, and score formula.

## Installation

```bat
cd C:\Users\Sreevalli\Downloads\geneware
python -m pip install -r requirements.txt
```

## Usage

### Browser workspace (default)

```bat
python -m geneware
```

Launches the GeneWeaver web workspace — a FastAPI backend
(`geneware/server.py`) serving a single-page scientific UI
(`geneware/static/`) — at `http://localhost:8501` (the browser opens
automatically; pass `--port N` to change it, and the launcher refuses
to silently attach to a stale process on the same port).

Eight views cover the full research workflow:

1. **Home** — project identity, genome workspace status (records,
   bases, GC%, base-composition bar, per-record overview), last-analysis
   card, real backend availability chips, the session's analysis
   history table, and a "how it works" stepper.
2. **Genome Workspace** — upload/example/clear controls, aggregate
   sequence statistics, a paged sequence viewer (up to 10,000 bp
   windows fetched via `/api/genome/sequence`, prev/next/jump
   navigation, per-base colouring), and a searchable records table.
3. **Guide Designer** — the single-screen analysis workflow:
   **Load Genome → Configure Guide → Analyze → Inspect Results → Export
   Report**. Drag-and-drop `.fasta`/`.fa`/`.fna` onto either genome
   panel, use the browse button, load the bundled example, or
   upload `data/bench_20mb.fasta` (20 Mbp, 3 records, 90 planted hits)
   for a realistic run; live record count, total bases, GC% and
   ambiguity stats plus a per-record sequence preview. Guide spacer
   with live IUPAC/length validation and coloured preview, PAM
   pattern(s), strand selection, max-mismatch slider, require-PAM
   toggle, and a live configuration summary; backend
   (auto/CPU/GPU/Dask) under *Advanced* and only offered when genuinely
   available. One prominent **Start Analysis** action with live chunk
   progress, elapsed time and a cooperative **Cancel** button
   (the scan stops at the next chunk boundary); duplicate runs are
   rejected.
4. **Results & Alignment** — completion banner, ranked candidates with
   score bars, search and strand/type/mismatch/min-score filters,
   click-row nucleotide-by-nucleotide alignment inspector
   (match/mismatch/IUPAC-ambiguous highlighting, PAM row, plus-strand
   context, score breakdown, prev/next navigation), and a measured
   run-metrics panel (scan/total time, throughput, chunks, peak
   memory, GPU/Dask detail when present).
5. **Research Reports** — CSV, JSON, HTML and PDF downloads generated
   by the real report engine, plus an HTML preview, and the
   scientific-notation note about the heuristic score.
6. **Performance** — real backend cards (CPU threads/engine, GPU
   device/VRAM/CC or the exact unavailability reason, Dask
   availability), a benchmark runner (`POST /api/benchmark`,
   background job with chunk progress) for cpu/gpu/dask/auto on the
   loaded genome, a recorded-run history table with per-row detail
   expansion (GPU H2D/kernel/D2H/VRAM timings, Dask backend, Python
   peak memory), and an automatic CPU-vs-GPU comparison card
   (speedup + candidate-signature consistency) whenever both backends
   benchmarked the identical workload.
7. **Analysis History** — every completed scan is persisted under
   `~/.geneware/analyses/` (override with `GENEWARE_DATA_DIR`). Reopen
   any run to inspect its stored candidates and alignments, regenerate
   CSV/JSON/HTML/PDF reports for it, or delete it. History survives
   restarts (`history.jsonl`).
8. **Settings** — persisted analysis defaults (processing mode, PAM,
   strands, mismatch tolerance, require-PAM, benchmark chunk size)
   applied to the configuration forms, plus real system info and the
   data-directory location.

The Genome Workspace also includes a **genome library**: uploaded
FASTA files are stored under `~/.geneware/genomes/` with cached
statistics, so they can be reloaded in any session, inspected, or
deleted.

Web API (`geneware/server.py`): `/api/system`, `/api/genome`,
`/api/genome/upload`, `/api/genome/example`, `/api/genome/sequence`,
`/api/genomes` (+ `/{name}/load`, `DELETE /{name}`),
`/api/analyze`, `/api/analysis`, `/api/analysis/cancel`, `/api/results`,
`/api/candidates/{rank}/alignment`, `/api/analyses` (+ `/{id}`,
`/{id}/results`, `/{id}/alignment`, `DELETE /{id}`),
`/api/benchmark`, `/api/benchmark/status`, `/api/benchmarks`,
`/api/history`, `/api/settings` (GET/PUT),
`/api/reports/{csv,json,html,pdf}` (optional `?analysis_id=` for saved
runs).

### Legacy Streamlit dashboard (optional)

```bat
python -m geneware --streamlit
```

Runs the older Streamlit UI (`geneware/webapp.py`) on the same port
with the same engine.

### Terminal dashboard (optional)

```bat
python -m geneware --textual
```

Workflow: **Genome Files** → Load Genome (or Load Example) →
**CRISPR Analysis** → enter guide, PAM, mismatches, backend →
**Analyze** (live chunk progress; **Cancel** stops cooperatively at
the next chunk) → review in **Alignment Results** → measure in
**Processing Performance** → check hardware in **CPU/GPU Status** →
export in **Reports and Exports**.

### CLI

```bat
python -m geneware.cli parse data\example.fasta
python -m geneware.cli scan data\example.fasta --guide CCCCggggnnnnAAAACCCC
python -m geneware.cli analyze data\example.fasta --guide CCCCggggnnnnAAAACCCC --backend cpu
python -m geneware.cli analyze data\example.fasta --guide CCCCggggnnnnAAAACCCC --backend dask --threads
python -m geneware.cli bench data\example.fasta --guide CCCCggggnnnnAAAACCCC
python -m geneware.cli bench data\bench_20mb.fasta --guide GAGTCCGAGCAGAAGAAGAA --compare
python -m geneware.cli bench data\bench_20mb.fasta --guide GAGTCCGAGCAGAAGAAGAA --backend dask --workers 4
python -m geneware.cli report data\example.fasta --guide CCCCggggnnnnAAAACCCC --out-dir reports
python -m geneware.cli gpu-status
```

Common options: `--chunk-size`, `--overlap`, `--pam`, `--strand`,
`--max-mismatches`, `--allow-pam-mismatch`, `--backend cpu|gpu|dask|auto`,
`--workers`, `--threads`, `--compare`, `--json`.
`GENEWEARE_ALIGNER_ENGINE=python` forces the pure-Python CPU engine
(for A/B benchmarking against the numba-JIT default).

## Testing

```bat
python -m pytest tests -q
```

122 tests cover: FASTA parsing edge cases, chunk boundaries, both
strands, PAM matching/validation, mismatch and ambiguity positions,
matched/genomic sequence provenance, exact-vs-near typing, deduplication,
scoring formula/breakdown/ranking, GPU detection contract + CPU fallback
and real GPU execution parity with CPU (skipped automatically when no GPU
backend is usable), numba-vs-Python engine parity, overlap validation,
multi-record/large-FASTA scans, compute_stats correctness, dask scan
equality with sequential results + pending/completed tracking, CSV/JSON/
HTML/PDF report generation and contents, pipeline backends +
memory-error surfacing, benchmark backend field, and Textual app smoke
tests (section mounting, genome load, full CPU analysis, results metrics,
filtering, sorting, candidate detail, quick export, and empty state),
auto-backend resolution, GPU VRAM field reporting, Dask worker-failure
capture / pending-completed accounting, GPU-vs-CPU parity on
IUPAC-ambiguous sequence, and Day-7 end-to-end tests: a synthetic
FASTA with a known guide+PAM site verified through analysis stats,
candidate coordinates/mismatches/PAM/score, all four report formats,
CLI `analyze --json`, invalid-input rejection, and a full dashboard
workflow (load -> overview -> analyze -> results -> cancel no-op).

A browser-level end-to-end check is also provided:

```bat
python -m geneware          # terminal 1: start the web workspace
python e2e_test.py          # terminal 2: Playwright UI walkthrough
```

`e2e_test.py` drives the real SPA (load example genome, upload
`test_upload.fasta`, configure and run an analysis, verify results,
alignment inspector, all four report downloads, invalid-guide
handling) and saves screenshots to `reports/shots/`.

## Coordinate & matching conventions

* Coordinates: 0-based, half-open `[start, end)` on the plus strand of
  each FASTA record (`record_id` = chromosome).
* `-` strand candidates match the reverse complement of `[start, end)`;
  `matched_sequence` is always in guide/candidate orientation while
  `genomic_sequence` remains plus-strand.
* PAM = 3 bases immediately 3' of the protospacer **on the candidate
  strand**; `pam_start`/`pam_end` give its plus-strand footprint.
  Edge windows that can't fit protospacer+PAM are skipped.
* `match_type=exact` requires zero mismatches and no compatible IUPAC
  ambiguity; otherwise the candidate is `near`.
* IUPAC-aware matching throughout; ambiguous bases preserved and reported
  in `ambiguous_positions`.

## Known limitations

* **GPU needs working CUDA libraries + an unblocked numba:** numba
  needs nvvm/nvrtc/cudart/libdevice (auto-provisioned from the
  `nvidia-cuda-*-cu12` pip wheels or a CUDA toolkit / `CUDA_HOME`). If
  an Application Control / WDAC policy blocks numba's native DLLs,
  `gpu-status` reports GPU unavailable and `auto` falls back to CPU —
  nothing is faked.
* **BioPython native extensions may be policy-blocked:** `Bio.AlignIO`'s
  `_codonaligner` and `Bio.SeqIO.TwoBitIO`'s `_twoBitIO` DLLs can be
  blocked on locked-down machines; `fasta.py` stubs them so FASTA
  parsing (pure Python) is unaffected. TwoBit/binary formats are
  unavailable there.
* **CPU engine needs numba for full speed:** without numba the
  encoded pure-Python fallback is correct but ~5x slower (measured
  below). Numba JIT-compiles on first scan (~1-2 s once per process).
* **Dask overhead on small chunk counts:** each worker process
  re-JIT-compiles the kernel and pickles chunk sequences; on the
  20 Mbp benchmark (23 chunks) sequential numba was faster than
  dask-processes. Dask pays off on larger inputs / more workers.
* **Dask threads are GIL-limited:** the njit kernel releases the GIL
  (`nogil=True`), but thread workers were still slower than processes
  in measurements — prefer `--workers N` (processes) for real speedup.
* **Terminal exports write files:** the dashboard/CLI write CSV/JSON/
  HTML/PDF reports to the configured output directory; there is no
  browser download manager.
* **`exact` is conservative:** any compatible IUPAC ambiguity makes a
  zero-mismatch candidate `near`, because the base identity is not fully
  resolved.
* Whole-record sequences are held in memory (BioPython `SeqIO`
  semantics); chunking bounds *scan* memory but not *parse* memory.
  Very large genomes may need a streaming parser (not implemented).
* Dask workers are CPU-only here; distributed GPU is not implemented.
* `tracemalloc` measures Python allocations only; GPU VRAM is only
  reported when a GPU backend actually runs.
* `Bio.AlignIO` and compiled BioPython modules can be unusable under a
  WDAC policy (shim covers FASTA needs).
* Chunk overlap must be ≥ guide length + PAM length (default 64).
