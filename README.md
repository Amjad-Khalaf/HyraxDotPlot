<p align="center">
    <img src="docs/images/logo.png" width="350" alt="HyraxDotPlot">
</p>

<h1 align="center">HyraxDotPlot</h1>

<p align="center">
    Interactive genome alignment visualisation
</p>

<p align="center">
    <img src="https://img.shields.io/badge/version-3.0.0-blue">
    <img src="https://img.shields.io/badge/python-3.10%2B-blue">
    <img src="https://github.com/Amjad-Khalaf/HyraxDotPlot/actions/workflows/ci.yml/badge.svg">
</p>

HyraxDotPlot is an interactive genome visualisation application designed for exploring pairwise genome alignments and assembly structure. It enables the generation of dot plots with optional sequence coverage tracks along the query and target genomes.

Version 3 is a substantial rewrite. It introduces a browser-based interface built using Shiny for Python and Bokeh with interactive alignment filtering, a modular code architecture and automated unit testing. Sorry this took a long time for me to implement!

![HyraxDotPlot_interface](docs/images/screenshot.png)

## Features

- Interactive genome-wide dotplots, with zooming and panning.
- Support for minimap2 PAF and MUMmer NUCMER coordinate files.
- Alignment filtering by sequence identity, alignment length and orientation.
- Optional query and target coverage tracks.
- Interactive drag-and-drop contig ordering.
- Customisable plot appearance and dimensions.
- PNG image export.
- Local execution through a browser-based interface.

## Installation

### Requirements

- Python 3.10 or later.
- Git.
- Web browser of your choice.

### Install from GitHub

Clone the repository:

```bash
git clone https://github.com/Amjad-Khalaf/HyraxDotPlot.git
cd HyraxDotPlot
```

Create a virtual environment:

```bash
python -m venv .venv
```

Activate the virtual environment on Linux or macOS:

```bash
source .venv/bin/activate
```

On Windows:

```powershell
.venv\Scripts\Activate.ps1
```

Install HyraxDotPlot:

```bash
python -m pip install .
```

## Quick start

Launch the application:

```bash
hyraxdotplot
```

HyraxDotPlot will start a local Shiny application and automatically open it in your default web browser.

![General interface](docs/images/panel.png)


To generate a dotplot:

1. Upload the query assembly FASTA index (see below for explanation of format).
2. Upload the target assembly FASTA index.
3. Select the alignment file format.
4. Upload the alignment file.
5. Optionally upload query and target coverage files.
6. Adjust alignment filters and plot appearance.

The query assembly is displayed along the horizontal axis, and the target assembly is displayed along the vertical axis.

## Input formats

### Assembly indices

Both assemblies require a FASTA index (`.fai`).

FASTA indices can be generated using SAMtools:

```bash
samtools faidx query.fasta
samtools faidx target.fasta
```

Contigs are initially ordered by decreasing sequence length and can subsequently be reordered within the application.

### PAF alignments

HyraxDotPlot supports Pairwise mApping Format (PAF) files containing the `de:f:` divergence tag.

For example, genome alignments can be generated using minimap2:

```bash
minimap2 -x asm5 -c target.fasta query.fasta > alignment.paf
```

The alignment identity score is calculated from the gap-compressed sequence divergence:

```
Identity (%) = 100 × (1 − divergence)
```

The minimap2 alignment preset should be selected according to the expected divergence between the assemblies.

### NUCMER alignments

HyraxDotPlot also supports tab-separated coordinate files generated using MUMmer.

```bash
nucmer --prefix=alignment target.fasta query.fasta
show-coords -T -l -H alignment.delta > alignment.coords
```

Sequence identity values are obtained directly from the coordinate file.

### Coverage tracks

Optional coverage tracks can be provided for either assembly using a tab-separated BEDGraph-style file containing at least four columns:

| Column | Description |
|---|---|
| 1 | Contig name |
| 2 | Start coordinate |
| 3 | End coordinate |
| 4 | Coverage depth |

Example:

```text
contig_1	0	1000	25.5
contig_1	1000	2000	32.0
contig_1	2000	3000	18.5
contig_2	0	1000	42.0
```

Coverage coordinates must be zero-based and half-open. Coverage values must be non-negative.

Query coverage is displayed above the dotplot, while target coverage is displayed to its right.

## Interactive visualisation

### Alignment filtering

Alignments can be filtered according to minimum sequence identity, minimum query alignment span and alignment orientation.

### Contig ordering

Open the contig ordering sidebar to rearrange query or target contigs using drag-and-drop controls. This sidebar is found on the right.

Alignment coordinates and coverage tracks are automatically recalculated to reflect the updated contig order.

![Contig reordering panel](docs/images/reordering_panel.png)


### Image export

Use the save button in the Bokeh toolbar to export the visualisation as a PNG image.

## Example dataset

Small example datasets are provided in `tests/fixtures/`.

| Input | Example file |
|---|---|
| Query assembly | `example.fai` |
| Target assembly | `target.fai` |
| PAF alignments | `example.paf` |
| NUCMER alignments | `example.coords` |
| Query coverage | `query_coverage.bed` |
| Target coverage | `target_coverage.bed` |

When using these small example datasets, set the minimum query alignment span to 0 bp to display the example alignments.

## Software architecture

I implemented a modular, layered architecture that separates genomic data processing, visualisation and user interface logic. I hope this separation improves maintainability, extensibility and testability.

### Package structure

```text
HyraxDotPlot/
├── .github/
│   └── workflows/
│       └── ci.yml
├── src/
│   └── hyraxdotplot/
│       ├── __init__.py
│       ├── cli.py
│       ├── models.py
│       ├── assembly.py
│       ├── coverage.py
│       ├── validation.py
│       ├── filtering.py
│       ├── projection.py
│       ├── parsers/
│       │   ├── paf.py
│       │   ├── nucmer.py
│       │   └── bed.py
│       ├── plotting/
│       │   ├── config.py
│       │   ├── dotplot.py
│       │   ├── tracks.py
│       │   └── layout.py
│       └── app/
│           ├── app.py
│           ├── ui.py
│           ├── server.py
│           ├── data.py
│           ├── embed.py
│           ├── ordering.py
│           └── www/
├── tests/
│   └── fixtures/
├── docs/
├── pyproject.toml
└── README.md
```

### Architectural components

| Component | Responsibility |
|---|---|
| Data models | Define structured representations of contigs, alignments and coverage windows using Python dataclasses. |
| Assembly management | Manage contig lengths, ordering, offsets and global genomic coordinates. |
| Parsers | Convert external alignment and coverage file formats into standardised internal data models. |
| Validation | Verify input consistency, contig identifiers and genomic coordinate boundaries. |
| Filtering | Select alignments according to user-defined filtering criteria. |
| Projection | Transform contig-relative coordinates into global assembly coordinates. |
| Plotting | Construct Bokeh dotplots, coverage tracks and combined visualisation layouts. |
| Application | Manage the Shiny user interface, reactive state, file uploads and user interactions. |
| Testing | Verify individual components using pytest and representative input fixtures. |

### Data processing workflow

The application processes genomic data through a series of independent stages:

1. **Parsing:** Input files are converted into the standardised Python data models defined.
2. **Validation:** Alignments and coverage windows are checked against their corresponding assemblies.
3. **Filtering:** Alignments are selected according to user-defined identity, length and orientation thresholds.
4. **Coordinate projection:** Contig-relative coordinates are transformed into global coordinates according to the current contig ordering.
5. **Visualisation:** Projected alignments and optional coverage tracks are rendered using Bokeh.
6. **Interaction:** Shiny manages reactive updates in response to changes in filtering, contig ordering and plot configuration.

#### Architecture overview

```mermaid
flowchart TD
    A[FAI files] --> D[Parsing and data models]
    B[PAF / NUCMER files] --> D
    C[BEDGraph files] --> D

    D --> E[Input validation]
    E --> F[Alignment filtering]
    E --> G[Coordinate projection]
    F --> G
    G --> H[Bokeh visualisation]
    H --> I[Shiny application]
    I --> J[Interactive browser interface]

    I -. Alignment filters .-> F
    I -. Contig ordering .-> G
    I -. Plot configuration .-> H

    classDef core fill:#e3f2fd,stroke:#1976d2,color:#222
    classDef plotting fill:#ede9fe,stroke:#7c3aed,color:#222
    classDef app fill:#e0f2f1,stroke:#00897b,color:#222

    class D,E,F,G core
    class H plotting
    class I,J app
```

## Why hyraxes?

I love hyraxes, that's all. No hyraxes have been substantially involved in the creation of this project.

[Hyrax chewing](docs/videos/hyrax.mp4)

## Development

Install HyraxDotPlot with development dependencies:

```bash
python -m pip install -e ".[dev]"
```

Launch the application in development mode:

```bash
shiny run --reload --launch-browser src/hyraxdotplot/app/app.py
```

Run the unit tests:

```bash
python -m pytest -v
```

Generate a test coverage report:

```bash
python -m pytest --cov=hyraxdotplot --cov-report=term-missing
```

Format and lint the source code:

```bash
ruff format src tests
ruff check src tests
```

Automated testing and code quality checks are performed using GitHub Actions.

## Built with

- Python
- Shiny for Python
- Bokeh
- Matplotlib
- SortableJS
- pytest
- Ruff

## Contributing

Contributions and pull requests are absolutely welcome. For substantial changes or new features, please consider opening an issue first to discuss.

## License

See the LICENSE file for licensing information.

## AI Declaration

Generative AI assistance was used during the development of this version for some software architecture planning, code development, debugging, and documentation. All code was manually written, tested, and implemented by me.