# influenza-phylogeny

![Python](https://img.shields.io/badge/python-3.11%2B-blue)
![License](https://img.shields.io/github/license/corvidfox/influenza-phylogeny)
![Typing](https://img.shields.io/badge/typing-Pyright%20strict-brightgreen)
![Tests](https://github.com/corvidfox/influenza-phylogeny/actions/workflows/tests.yml/badge.svg)

A modular, strictly typed Python package for end-to-end influenza phylogenetic analysis—from accession curation and sequence retrieval through multi-backend alignment, evolutionary distance calculation, Neighbor-Joining tree inference, metadata annotation, Newick I/O, and multi-backend visualization.

Built as a portfolio refactoring of an earlier single-script prototype (preserved in [`docs/archive/original_project.py`](docs/archive/original_project.py)), this project emphasizes clean software architecture, reproducible caching, reference-library validation, and thorough unit/integration testing.

## Features

### 1. Sequence Acquisition, Caching & Metadata (`influenza_phylogeny.sequences`)
- **Accession management (`accessions.py`):** Loads, validates, and normalizes accession IDs from tabular input files.
- **FASTA retrieval & caching (`fasta.py`, `cache.py`):** Fetches nucleotide and protein sequences from NCBI Entrez with local content-addressed caching to avoid redundant API requests and support reproducible runs.
- **Metadata & conflict resolution (`metadata.py`):** Combines user-supplied strain metadata (such as vaccine-component flags) with NCBI-fetched records, logging conflicts and resolution tables as CSVs.

### 2. Multiple Sequence Alignment (`influenza_phylogeny.sequences.alignment`)
- **Unified alignment interface (`core.py`):** Supports swapping alignment backends without changing downstream code:
  - `biotite`
  - `pyfamsa`
  - `pymuscle5`
  - `skbio`
- **Validation & diagnostics (`validation.py`, `diagnostics.py`):** Checks aligned sequence invariants and summarizes alignment quality metrics.

### 3. Phylogenetic Inference & Persistence (`influenza_phylogeny.phylogeny`)
- **Evolutionary distance calculation (`distance.py`):**
  - **Nucleotide models:** `identity` ($p$-distance), `jc69`, `k80`, and `tn93` (using empirical pooled A/C/G/T frequencies).
  - **Protein models:** `poisson` (evolutionary multiple-hit correction), `blosum62`, and `pam250` (scoring-matrix dissimilarities via Biopython).
  - **Gap handling:** `pairwise` deletion, `complete` deletion, and strict `error` rejection.
- **Tree construction & validation (`construction.py`, `validation.py`):** Infers Neighbor-Joining (`nj`) phylogenies as Biopython `Tree` objects and validates tip sets and tree structure.
- **Annotation & Newick I/O (`annotation.py`, `io.py`):** Attaches accession-linked metadata without mutating input trees or alignments, and reads/writes trees in Newick format.

### 4. Multi-Backend Visualization (`influenza_phylogeny.visualization`)
- **Unified `render()` interface (`core.py`, `models.py`):** Returns reusable rendered-tree objects with consistent `display()` and `write()` methods while exposing native backend objects for custom styling.
- **`biopython` (Matplotlib):** Publication-quality static figures (SVG, PNG, PDF).
- **`ete4` (Smartview):** Interactive browser-based exploration with custom layouts and PNG snapshot export via Selenium.
- **`plotly`:** Zero-server interactive browser/notebook plots with hover tooltips and standalone HTML export (plus static export via Kaleido).

| Backend | Best suited for | Interactive in Jupyter? | Direct styling object | Export formats |
| :--- | :--- | :---: | :--- | :--- |
| **`biopython` (Matplotlib)** | Publication-quality static figures | No (static) | `figure`, `axes` | SVG, PNG, PDF |
| **`ete4` (Smartview)** | Deep exploration of larger trees | Local server (`127.0.0.1:5000`) | `tree`, `layouts` | PNG (via Selenium) |
| **`plotly`** | Shareable plots with metadata hover tooltips | Yes (zero-server) | `figure` (`go.Figure`) | HTML, PNG, SVG, PDF |

*(Note: On Windows, static SVG exports from Plotly via Kaleido may omit text elements depending on system font configuration; standalone HTML or PNG export is recommended for that backend.)*

## Installation

### From GitHub (pip, Python 3.11+)

```bash
# Base installation
pip install "git+https://github.com/corvidfox/influenza-phylogeny.git"

# With optional extras (adjust names to match pyproject.toml)
pip install "influenza-phylogeny[plotly] @ git+https://github.com/corvidfox/influenza-phylogeny.git"
pip install "influenza-phylogeny[ete4] @ git+https://github.com/corvidfox/influenza-phylogeny.git"
```

### Conda Environment & Local Development

An `environment.yml` file is included for recreating the development Conda environment:

```bash
git clone https://github.com/corvidfox/influenza-phylogeny.git
cd influenza-phylogeny
conda env create -f environment.yml
conda activate phylo_proj
pip install -e .
```

## Project Structure

```text
influenza-phylogeny/
├── docs/
│   ├── archive/
│   │   └── original_project.py      # Original standalone prototype
│   └── vignette/
│       ├── vignette.ipynb           # End-to-end 2007–2008 HA/NA walkthrough
│       ├── .env.example             # Example environment variables for Entrez
│       └── data/                    # Raw accession tables, sequence cache, and results
├── src/influenza_phylogeny/
│   ├── constants.py
│   ├── cli.py
│   ├── sequences/
│   │   ├── accessions.py
│   │   ├── cache.py
│   │   ├── fasta.py
│   │   ├── metadata.py
│   │   └── alignment/               # core, validation, diagnostics, 4 backends
│   ├── phylogeny/                   # distance, construction, validation, annotation, io
│   └── visualization/               # core, models, 3 backends (biopython, ete4, plotly)
├── tests/                           # Unit and integration test suite
├── environment.yml
├── pyproject.toml
├── pyrightconfig.json
└── LICENSE
```

## Vignette

See [`docs/vignette/vignette.ipynb`](docs/vignette/vignette.ipynb) for a complete walkthrough using a 2007–2008 seasonal influenza data set (`HA` and `NA`, both nucleotide and protein), including NCBI metadata conflict resolution, multiple sequence alignment, evolutionary distance validation, Newick export/reload, and rendering across all three visualization backends.

## Testing & Validation

Unit and offline integration tests run via `pytest` without requiring live network access, browser windows, or external binaries:

```bash
pytest
```

Static type checking is configured via `pyrightconfig.json` (Pyright strict mode). Distance implementations are validated against established reference libraries in the automated test suite:

| Model | Validation / Reference Implementation |
| :--- | :--- |
| `identity` (nucleotide) | Biopython `DistanceCalculator("identity")` |
| `jc69` / `k80` | `scikit-bio` (`skbio.sequence.distance.jc69` / `k2p`) |
| `tn93` | [CDC `tn93` Python package](https://pypi.org/project/tn93/) |
| `poisson` | Closed-form analytic checks ($-\ln(1 - p)$) and saturation boundaries |
| `blosum62` / `pam250` | Delegates to Biopython `DistanceCalculator`; verified for valid matrix invariants |

## License

See [`LICENSE`](LICENSE) for details.