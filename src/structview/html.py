r"""Self-contained interactive HTML 3D structure builder sharing the exact JS/CSS core with `StructureWidget`."""

import json
import uuid
from pathlib import Path
from typing import Any, ClassVar, final

from structview.parser import AlleleRecord, ColorTrack, InputFormat, SiteGroup, StructureData


@final
class HtmlStructure(str):
    r"""HTML string subclass implementing `_repr_html_()` and standalone 3D HTML rendering."""

    _ASSET_DIR: ClassVar[Path] = Path(__file__).parent
    _CDN_3DMOL_URL: ClassVar[str] = "https://cdn.jsdelivr.net/npm/3dmol@3.0.0/build/3Dmol-min.js"

    def _repr_html_(self) -> str:
        r"""Return self for IPython, Jupyter, and marimo HTML rendering."""
        return str(self)

    @classmethod
    def _standalone_viewer_js(cls) -> str:
        raw_js = (cls._ASSET_DIR / "viewer.js").read_text(encoding="utf-8")
        cleaned = raw_js.replace("export function mountStandalone", "function mountStandalone")
        return cleaned.replace("export default { render };", "")

    @classmethod
    def render(
        cls,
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
        cdn: bool = False,
        standalone: bool = True,
    ) -> HtmlStructure:
        r"""Render a 3D structure with allele and site overlays into self-contained HTML.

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
            title: Optional heading displayed for the rendered structure.
            cdn: Load 3Dmol.js from jsDelivr CDN when `True` instead of inlining the vendored bundle.
            standalone: Wrap output in a complete `<!DOCTYPE html>` document when `True`.

        Returns:
            Self-contained HTML document or embeddable fragment.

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

        dom_id = f"sv-{uuid.uuid4().hex[:10]}"
        css_text = (cls._ASSET_DIR / "viewer.css").read_text(encoding="utf-8")
        viewer_js = cls._standalone_viewer_js()
        state_json = json.dumps(
            {
                "payload": payload,
                "color_by": color_by,
                "selected_id": selected_id,
                "selected_residues": list(selected_residues or []),
                "mute_fixed": mute_fixed,
                "height": height,
            }
        ).replace("</", "<\\/")

        if cdn:
            engine_tag = f'<script src="{cls._CDN_3DMOL_URL}"></script>'
        else:
            vendor_js = (cls._ASSET_DIR / "vendor" / "3dmol-min.js").read_text(encoding="utf-8")
            engine_tag = (
                "<script>\n"
                "if (!globalThis.$3Dmol && !globalThis['3Dmol']) {\n"
                "  (function() {\n" + vendor_js + "\n  }).call(globalThis);\n"
                "  globalThis.$3Dmol = globalThis.$3Dmol || globalThis['3Dmol'];\n"
                "}\n"
                "</script>"
            )

        fragment = (
            f"<style>{css_text}</style>\n"
            f'<div id="{dom_id}"></div>\n'
            f"{engine_tag}\n"
            f"<script>\n(function() {{\n{viewer_js}\n"
            f"  const host = document.getElementById({json.dumps(dom_id)});\n"
            f"  mountStandalone(host, {state_json});\n"
            f"}})();\n</script>"
        )

        if not standalone:
            return cls(fragment)

        doc = (
            "<!DOCTYPE html>\n"
            '<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            f"<title>{struct_data.title}</title>\n"
            '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
            '</head>\n<body style="margin:0;padding:12px;background:transparent;">\n'
            f"{fragment}\n"
            "</body>\n</html>"
        )
        return cls(doc)
