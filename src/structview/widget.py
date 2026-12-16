r"""AnyWidget 3D protein structure component for marimo and Jupyter notebooks."""

from pathlib import Path
from typing import Any, ClassVar, final

import anywidget
import traitlets

from structview.parser import AlleleRecord, ColorTrack, InputFormat, SiteGroup, StructureData


@final
class StructureWidget(anywidget.AnyWidget):
    r"""Interactive 3D protein structure AnyWidget mapping alleles, frameshifts, and site annotations.

    Wrap with `mo.ui.anywidget(StructureWidget(...))` in marimo to reactively read
    `widget.value["selected_id"]`, `widget.value["selected_residues"]`,
    `widget.value["color_by"]`, and `widget.value["mute_fixed"]`.

    Attributes:
        structure: Normalized `StructureData` loaded into this widget.
        alleles: Parsed `AlleleRecord` entries overlaid on the structure.
        sites: Parsed `SiteGroup` annotation tracks overlaid on the structure.
    """

    _ASSET_DIR: ClassVar[Path] = Path(__file__).parent
    _esm = (
        "if (!globalThis.$3Dmol && !globalThis['3Dmol']) {\n"
        "  (function() {\n"
        + (_ASSET_DIR / "vendor" / "3dmol-min.js").read_text(encoding="utf-8")
        + "\n  }).call(globalThis);\n"
        "  globalThis.$3Dmol = globalThis.$3Dmol || globalThis['3Dmol'];\n"
        "}\n" + (_ASSET_DIR / "viewer.js").read_text(encoding="utf-8")
    )
    _css = _ASSET_DIR / "viewer.css"

    payload = traitlets.Dict().tag(sync=True)
    color_by = traitlets.Unicode("plddt").tag(sync=True)
    selected_id = traitlets.Unicode("").tag(sync=True)
    selected_residues = traitlets.List(traitlets.Int()).tag(sync=True)
    mute_fixed = traitlets.Bool(True).tag(sync=True)
    height = traitlets.Int(540).tag(sync=True)

    def __init__(
        self,
        structure: StructureData | Path | str | bytes,
        *,
        alleles: Any = None,
        sites: Any = None,
        fmt: InputFormat = "auto",
        chain: str | None = None,
        color_by: ColorTrack = "plddt",
        selected_id: str = "",
        selected_residues: list[int] | None = None,
        mute_fixed: bool = True,
        genetic_code: int = 11,
        height: int = 540,
        title: str = "",
    ) -> None:
        r"""Initialize an interactive `StructureWidget` from PDB/mmCIF coordinates and overlays.

        Args:
            structure: `StructureData`, file path (`.pdb`, `.cif`, `.gz`, `.zst`), raw text, or bytes.
            alleles: Optional duck-typed `AlignmentData`, DataFrame, or sequence of allele mappings.
            sites: Optional site/domain annotation DataFrame or sequence of mappings.
            fmt: Explicit format override (`"auto"`, `"cif"`, `"mmcif"`, or `"pdb"`).
            chain: Optional chain identifier to display.
            color_by: Initial residue color track (`"plddt"`, `"sites"`, or `"variants"`).
            selected_id: Initial selected allele identifier.
            selected_residues: Optional list of 1-based residue positions selected initially.
            mute_fixed: De-emphasize fixed substitutions shared across all isolates.
            genetic_code: NCBI genetic code (`11` bacterial/plastid or `1` standard).
            height: Viewport height in pixels.
            title: Optional heading displayed for the structure.

        Raises:
            ValueError: If `color_by` or `height` is invalid.
        """
        if color_by not in StructureData.VALID_COLOR_TRACKS:
            raise ValueError(
                f"Unsupported color_by {color_by!r}; choose from {sorted(StructureData.VALID_COLOR_TRACKS)}."
            )
        if height <= 0:
            raise ValueError(f"height must be positive, got {height}.")

        struct_data = StructureData.load(structure, fmt=fmt, chain=chain, title=title)
        parsed_alleles = AlleleRecord.parse(alleles, ref_aa=struct_data.sequence, genetic_code=genetic_code)
        parsed_sites = SiteGroup.parse(sites)
        payload = struct_data.to_payload(
            alleles=parsed_alleles,
            sites=parsed_sites,
            title=title or struct_data.title,
        )

        self.structure: StructureData = struct_data
        self.alleles: list[AlleleRecord] = parsed_alleles
        self.sites: list[SiteGroup] = parsed_sites

        super().__init__(
            payload=payload,
            color_by=color_by,
            selected_id=selected_id,
            selected_residues=list(selected_residues or []),
            mute_fixed=mute_fixed,
            height=height,
        )
