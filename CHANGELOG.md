## Changelog

All notable changes to HyraxDotPlot are documented in this file.

[3.0.0]
Version 3 introduces a substantial redesign of HyraxDotPlot, transitioning from a standalone command-line script to a modular, browser-based Python application.

## Added
- Interactive graphical interface using Shiny for Python.
- Reactive alignment filtering by sequence identity, query alignment span and orientation.
- Drag-and-drop contig reordering for both assemblies.
- Automatic coordinate recalculation following contig reordering
- Interactive plot resizing and appearance controls.
- Installable Python package with a dedicated hyraxdotplot launch command.
- Structured data models using Python dataclasses.
- Input validation and descriptive error messages.
- Automated unit testing using pytest.
- Code formatting and linting using Ruff.
- Continuous integration using GitHub Actions.
- Updated documentation and example datasets.
- MIT license.


## Changed
- Completely refactored the software into a modular, layered architecture.
- Separated genomic data processing, visualisation and user interface logic.
- Standardised internal genomic coordinates to zero-based, half-open intervals.
- Standardised query and target axis assignments across supported alignment formats.
- Redesigned coverage track visualisation and layout management.
- Changed coverage tracks to a linear scale.
- Improved handling of alignment orientation and sequence divergence.
- Replaced command-line configuration with interactive browser-based controls.


## Fixed
- Incorrect handling of reverse-strand PAF alignments.
- Inconsistent coordinate handling between alignment formats.
- Incorrect handling of missing PAF divergence tags.
- Coverage window sizing for variable-length intervals.

## Removed
- Legacy command-line interface and associated arguments.
- Gene annotation tracks.
- Highlighted genomic regions.
- Assembly curation functionality.
- Legacy SVG and standalone HTML export options.


## Breaking changes
Version 3 is a substantial rewrite and is not backwards compatible with the previous command-line interface. Users should consult the updated README for installation instructions, supported input formats and application usage.

[2.0.0]
Previous standalone implementation of HyraxDotPlot.