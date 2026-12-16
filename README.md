# `structview`

Interactive 3D protein structure viewer for **marimo / Jupyter (`AnyWidget`)** and **standalone zero-CDN HTML exports**, built as a companion to [`alnview`](https://github.com/tomdstanton/alnview).

## Highlights

- **Single lightweight dependency (`anywidget`), zero CDN requests by default:** Vendors 3Dmol.js inline so widgets and exported `.html` documents work offline in marimo, Jupyter, and static sites.
- **PDB & mmCIF structure parsing:** Loads `.cif` / `.mmcif` / `.pdb` structures (including `.gz` and `.zst`) with per-residue sequence and B-factor / pLDDT extraction.
- **Allele & frameshift mapping:** Maps missense substitutions, frameshifts (junction marker, out-of-frame peptide spans, and ghosted C-terminal loss), and split/truncated segments from duck-typed `alnview.parser.AlignmentData` or Polars/pandas DataFrames onto 3D coordinates.
- **Functional site overlays & marimo reactivity:** Overlays per-residue and interval annotations (for example InterProScan or CDD pockets and domains) with bidirectional `selected_id`, `selected_residues`, `color_by`, and `mute_fixed` state sync.

## Installation

```bash
uv add structview
```

## Usage

### In marimo

```python
import marimo as mo
from structview.widget import StructureWidget

viewer = mo.ui.anywidget(
    StructureWidget("model.cif.zst", alleles=calls_df, sites=sites_df, color_by="variants")
)
viewer
```

In a downstream cell:

```python
viewer.value["selected_id"]
viewer.value["selected_residues"]
```

### Standalone HTML export & data parsers

```python
from pathlib import Path
from structview.html import HtmlStructure
from structview.parser import AlleleRecord, SiteGroup, StructureData

structure = StructureData.load("model.cif.zst")
alleles = AlleleRecord.parse(calls_df, ref_aa=structure.sequence, genetic_code=11)
sites = SiteGroup.parse(sites_df)

html_doc = HtmlStructure.render(structure, alleles=calls_df, sites=sites_df, color_by="sites")
Path("structure.html").write_text(html_doc, encoding="utf-8")
```
