# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project overview

SeqAnalyzer Pro is a local desktop-style web app for batch Sanger sequencing comparison and mutation screening (`.ab1`/`.abi`, `.seq`, FASTA, plain text against a local DNA/AA template library). The backend is a single FastAPI file (`main.py`) and the frontend is a single self-contained `index.html` with inline CSS/JS. There is no frontend build step and no test framework beyond `unittest`.

## Data policy (critical)

The public repository must never contain real biological data or generated artifacts. All tests, examples, and fixtures must use sequences created from scratch for this repo (see `examples/` and `tests/`); do not use renamed real sequences.

- Never commit `templates.json`, `key_mutants.json` (or their `.bak`), or any `.ab1`, `.abi`, `.seq`, `.fasta`, `.fa`, `.fas`, `.fna`, `.exe`, `.msi` files.
- Never commit `build/`, `dist/`, `__pycache__/`, or backup folders; files over 5 MiB are rejected.
- `scripts/validate_public_repo.py` enforces these rules on tracked files via `git ls-files` and is part of CI; run it before every commit. It cannot catch real data in new test files, so review manually.
- The repo has no open-source license yet (all rights reserved); don't copy or add license/headers without asking.

## Commands

Use `python` from `.venv` (created with Python 3.12 per README; `.venv/bin/python` on macOS/Linux, `.venv\Scripts\python` on Windows).

```bash
# Run app from source (binds 127.0.0.1, auto-opens browser, falls back through ports 8000-8019)
python main.py
# Disable auto-opening the browser (used by the macOS launcher)
SEQ_ANALYZER_NO_BROWSER=1 python main.py

# Run all tests (artificial-data regression test)
python -m unittest discover -s tests -v

# Run a single test
python -m unittest tests.test_synthetic_quick_align.SyntheticQuickAlignTests.test_aa_query_reports_one_artificial_substitution -v

# Pre-commit checks (also what CI runs, plus Windows PyInstaller build)
python -m py_compile main.py
python scripts/validate_public_repo.py

# Build Windows single-file EXE -> dist/SeqAnalyzer_Pro.exe
python -m PyInstaller --noconfirm --clean SeqAnalyzer_Pro.spec

# Build macOS app bundle -> "SeqAnalyzer Pro.app" (in repo root, ignored by git)
bash build/macos/build.sh
```

There is no configured linter or formatter.

## Backend architecture (`main.py`)

Everything lives in one module. Importing it has side effects: it prints resolved paths and creates the FastAPI app.

- **Paths & storage**: When frozen (`sys.frozen`), `BASE_DIR` is the executable's directory and `RESOURCE_DIR` is `sys._MEIPASS`; from source both are the repo directory. `index.html` is loaded from `RESOURCE_DIR`, while the template database is always `templates.json` next to the executable/`main.py` (never shipped by git).
- **DB layer**: `load_db()` / `save_db()` guard a JSON array of template records with an `RLock` (`DB_LOCK`). Saves are atomic (temp file + `fsync` + `.bak` copy + `os.replace`). `load_db()` tolerates missing, empty, or corrupt files by returning `[]` and defaulting missing `category` to `"默认酶库"`. Template identity is the pair `(name, is_aa)` — same-name DNA and AA templates may coexist. Key-mutant records are stored separately in `key_mutants.json` via `load_key_mutants()` / `save_key_mutants()` with the same atomic-write pattern and its own lock; records include an enzyme AA sequence snapshot, mutation list (position/wt/mut/optional codon), and a `linked_results` array of starred sequencing result snapshots.
- **DNA/AA preference**: `prefer_dna_variants()` drops same-name AA templates when a DNA variant is in the candidate set; it is applied after category filtering. Explicit single-template batch mode narrows by `manual_wt_is_aa` before this so users can force the AA variant.
- **Alignment primitives**: `clean_sequence()` (FASTA via Biopython or raw uppercase letters), `translate_dna()` (pads with `N` to full codons), `do_alignment()` (Biopython `PairwiseAligner`, global mode with free end gaps; DNA: match 2/mismatch -1/open -2/extend -0.5; AA: 3/-1/-5/-0.5), `get_core_boundaries()` (trims short terminal garbage blocks: gap threshold 15, blocks <40 residues dropped), `calculate_identity()` (matches / overlap length over core region), `extract_mutations()` (reports point mutations as `{"type":"点突变","pos","wt_char","mut_char","qual","center_q"}`). Quality for a mutation is the minimum of its aligned position and nearest non-gap neighbor quality; non-AB1 sequences use quality 40. `get_aa_quality()` takes the minimum Phred score per codon; `map_quality_to_aligned()` maps qualities onto gapped alignments (`-1` for gaps).
- **AB1 handling**: frontend base64-encodes `.ab1`/`.abi` bytes and sends them in `TestSequence.seq` with `is_ab1=true`; backend decodes via `SeqIO.read(..., "abi")` for sequence and `letter_annotations["phred_quality"]`. Reverse orientation reverses the quality array too.
- **`process_single_seq()`**: core batch worker. Auto mode tries all templates in `target_category` (or all if `"all"`/unset) and skips candidates with identity below `AUTO_ALIGN_IDENTITY_THRESHOLD` (0.70); manual mode uses the named template. AA templates compare WT AA against translated test DNA across forward/reverse x 3 frames. DNA templates align NT forward/reverse and also select best AA frame. Picks highest alignment score; returns per-template `nt_data`/`aa_data` (`wt_aligned`, `match_symbols`, `test_aligned`, `test_qual`, `mutations`) plus `best_frame` (`+1..-3` or `"AA"`).
- **Endpoints**:
  - `GET /` — serves `index.html` with no-cache headers.
  - `GET/POST/PUT/DELETE /api/templates` — CRUD; `PUT` uses `TemplateUpdateInput(original_name, original_is_aa, template)`; delete takes `?is_aa=` (required if both DNA and AA share a name).
  - `POST /api/templates/import-xlsx`, `GET /api/templates/export-xlsx`, `GET /api/templates/xlsx-template` — stdlib-only multi-sheet XLSX template import/export (each sheet is a category; columns `id,type,sequence`; no external spreadsheet dependency).
  - `POST /api/quick-align` — one template vs one query; `query_is_aa=true` takes a separate AA-to-AA path (WT DNA translated frame 0); AB1 rejected for AA queries.
  - `POST /api/library-search` — ranks all templates by `(identity, score)`. DNA query vs DNA template tests forward and reverse complement; DNA query vs AA template scans 6 frames; AA query vs DNA template translates WT frame 0. If `is_aa` is omitted, `infer_query_is_aa()` treats only IUPAC DNA characters as DNA.
  - `POST /api/template-aa` — returns the AA sequence for a template (AA passthrough or DNA frame-0 translation) used by the key-mutant sequence editor.
  - `POST /api/plasmid-detect-features` — matches a plasmid sequence against the bundled NCBI-derived feature library (`feature-library.json`, loaded from `RESOURCE_DIR`; see `THIRD_PARTY_NOTICES.md`) on both strands/circular wrap, with approximate DNA matching and six-frame protein matching for recoded CDS parts.
  - `POST /api/plasmid-compare` — compares a DNA template via local alignment or an AA template via six-frame plasmid translation; returns ranked CDS/frame candidates, NT/AA alignments, substitution/indel/frameshift/truncation events, and matched coordinates for map overlay. When an AA template has a same-name DNA library template, nucleotide events come from the DNA reference.
  - `GET/POST /api/key-mutants`, `DELETE /api/key-mutants/{id}`, `POST /api/key-mutants/{id}/links`, `DELETE /api/key-mutants/{id}/links/{link_id}` — local key-mutant CRUD and linking starred result snapshots.
  - `POST /api/key-mutants/import-xlsx`, `GET /api/key-mutants/export-xlsx`, `GET /api/key-mutants/xlsx-template` — stdlib-only multi-sheet XLSX key-mutant import/export. Each sheet is an enzyme category; columns are `id,template,type,mutations,aa_sequence`; mutation text format is `K2R(CGC); G4W(TGG)`. Codons are validated against the genetic code; duplicates/invalid rows are skipped.
  - `GET /api/music/tracks`, `GET/HEAD /api/music/tracks/{id}` — scans `MUSIC_DIR` (`BASE_DIR/music`, overridable with `SEQ_ANALYZER_MUSIC_DIR`; git-ignored) recursively for mp3/wav/ogg/opus/m4a/aac/flac and streams tracks with HTTP Range support for the P5R skin music player.
  - `POST /api/align` — batch analysis returning NDJSON (`Content-Type: application/x-ndjson`) from `alignment_stream_generator`: `start`, `progress`, `finish` (includes results in input order), or `error`. Uses `ProcessPoolExecutor` with `max(1, cpu_count()-2)` workers; request carries all files inline.
- Server middleware restricts hosts to `127.0.0.1`/`localhost` and CORS origins to `http://127.0.0.1:8000`/`http://localhost:8000`.

## Frontend architecture (`index.html`)

Single HTML document; a home view plus six module views (`view-standard`, `view-quick`, `view-search`, `view-plasmid`, `view-keymutants`, `view-library`) switched by `showView()`. Global `state` holds templates plus independent per-module state (`standard`, `quick`, `search`, `plasmid`, `keymutants`, `library`). The `keymutants` view and star buttons on result rows share the mutation editor: the enzyme AA sequence map fetches `/api/template-aa` and renders as a dark line-by-line monospace sequence (matching `createAlignmentView`), clicking a residue opens a cursor-positioned popup for new AA/codon, and the star modal shows the sequencing alignment beside the enzyme map in a responsive two-pane layout with numbered steps. The `plasmid` view parses FASTA/plain/GenBank in the browser (`parsePlasmidInput`, `computePlasmidStats`) and renders SVG circular/linear maps with directly labelled feature arcs (no enzyme-site or side info/list panels), zoom controls, and a collapsed paste-sequence loader. The right column hosts the enzyme-template compare form; the former full-sequence panel was removed and the module is titled 三代测序比对. The key-mutants view lists saved records above the new-record editor. Sequence text is sent to the local backend only for `/api/plasmid-detect-features` and `/api/plasmid-compare`; auto-annotation runs automatically for unannotated FASTA (with optional `plasmid_type` profiles such as `pet22b` filtering the bundled library), hovering the SVG shows a fixed sequence+annotation inspector around the pointed base, and comparison adds a `目的基因` feature plus insertion/deletion/truncation markers on the map and shows only the NT/AA alignment views below.

- `standard` and `search` both call `executeBatch()`, which reads selected files into base64/text payloads (`fileToPayload`), POSTs `/api/align`, and consumes the NDJSON stream in `parseNdjsonResponse()` to update progress and render results. `quick` calls `/api/quick-align` directly. `search` uses the File System Access API (`showDirectoryPicker`) with the handle persisted in IndexedDB (`SeqAnalyzerDirectoryStore`); if unavailable it falls back to the `<input webkitdirectory>` compatibility path.
- Page style selector: the header `<select id="uiThemeSelect">` switches between "原始默认风格", 67 styles from uistyleguide.com embedded as JSON in `<script id="uiThemeData">`, and the special `p5r-special` P5R skin. `initUiThemeSelector()` / `applyUiTheme()` inject regular theme CSS into `#activeUiThemeStyle`, persist the slug in `localStorage` (`seqAnalyzerUiTheme`), and always append `UI_THEME_CORE_PRESERVE_CSS` so alignment blocks, AA sequence maps, plasmid maps and hover cards keep their original styling. The selector is excluded from `enhanceSelect()`.
- P5R special skin (`p5r-special`): scoped CSS lives in `<style id="p5rSkinStyles">` under `body.p5r-mode`; `.p5r-only` hides the extra P5R header/splash/wipe/cursor/music dock in other styles. On activation `p5EnsureInit()` / `p5ActivateP5rMode()` set up the sidebar `#p5rHeader`, `#p5rThemeSelect` style switcher, title splash, diagonal wipe in `showView()`, star cursor, Web Audio SFX, and the HTMLAudioElement playlist (`p5LoadMusicLibrary()` → `/api/music/tracks`, `p5RenderPlaylist()`, auto-next on `ended`, dock + `#musicModal`). Key-mutant XLSX controls mirror the library UI. Music files are local only and ignored by git (`music/`).
- Supported extensions: `.seq`, `.fasta`, `.fa`, `.fas`, `.fna`, `.txt`, `.ab1`, `.abi`. Results are rendered client-side (`renderResultSet`, alignment viewer `createAlignmentView`); quality threshold for low-quality highlighting is `QUALITY_THRESHOLD = 20`. CSV and offline HTML exports are built client-side from the rendered DOM (`exportCsv`, `exportHtml`), not from backend endpoints.
- `API_BASE` is empty when served over HTTP and `http://127.0.0.1:8000` if the page is opened from `file:`.

## macOS launcher (`build/macos/`)

`build.sh` compiles `Launcher.m` (a native Cocoa app with no window) into `SeqAnalyzer Pro.app`, embeds the absolute project path in `Contents/Resources/project.path`, and launches `.venv/bin/python main.py` with `SEQ_ANALYZER_NO_BROWSER=1`. The launcher watches stdout for the uvicorn port line, opens the URL in the browser, and writes logs to `~/Library/Logs/SeqAnalyzerPro.log`. The app bundle and `build/` are git-ignored.
