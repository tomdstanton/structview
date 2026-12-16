"""Unit tests for structview PDB/mmCIF, allele/frameshift, site, AnyWidget, and HTML builders."""

from compression import zstd
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl
import pytest

from structview.html import HtmlStructure
from structview.parser import AlleleRecord, StructureData
from structview.widget import StructureWidget

MINI_PDB = """\
ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00 94.50           C
ATOM      2  CA  VAL A   2       3.800   0.000   0.000  1.00 91.20           C
ATOM      3  CA  ASP A   3       7.600   0.000   0.000  1.00 85.00           C
ATOM      4  CA  ASN A   4      11.400   0.000   0.000  1.00 62.40           C
ATOM      5  CA  LEU A   5      15.200   0.000   0.000  1.00 45.10           C
ATOM      6  CA  LYS A   6      19.000   0.000   0.000  1.00 92.00           C
END
"""

MINI_CIF = """\
data_MINI
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.B_iso_or_equiv
ATOM CA MET A 1 95.10
ATOM CA VAL A 2 92.30
ATOM CA ASP A 3 88.00
ATOM CA ASN A 4 74.50
ATOM CA LEU A 5 55.20
ATOM CA LYS A 6 91.00
"""


@dataclass
class DummyRow:
    id: str
    aa: str
    nt: str | None = None
    meta: str = "1"
    badges: list[str] = field(default_factory=list)
    variants: str = ""


@dataclass
class DummyAlignment:
    rows: list[DummyRow]
    ref_aa: str


def test_load_pdb_and_cif_sequence_and_plddt() -> None:
    s_pdb = StructureData.load(MINI_PDB)
    assert s_pdb.fmt == "pdb"
    assert s_pdb.chain == "A"
    assert s_pdb.sequence == "MVDNLK"
    assert [r.plddt for r in s_pdb.residues] == [94.5, 91.2, 85.0, 62.4, 45.1, 92.0]

    s_cif = StructureData.load(MINI_CIF)
    assert s_cif.fmt == "cif"
    assert s_cif.sequence == "MVDNLK"
    assert s_cif.residues[0].plddt == pytest.approx(95.1)


def test_parse_alleles_from_duck_typed_alnview_and_frameshift() -> None:
    aln = DummyAlignment(
        ref_aa="MVDNLK",
        rows=[
            DummyRow(id="allele_001", aa="MVGNLK", meta="10", variants="D3G"),
            DummyRow(
                id="allele_002",
                aa="MVGQ*X",
                meta="2",
                badges=["fs", "stop"],
                variants="8A>G, 10delA",
            ),
        ],
    )
    alleles = AlleleRecord.parse(aln, ref_aa="MVDNLK")
    assert len(alleles) == 2
    a1 = next(a for a in alleles if a.id == "allele_001")
    assert [s.label for s in a1.substitutions] == ["D3G"]
    assert a1.count == 10

    a2 = next(a for a in alleles if a.id == "allele_002")
    assert a2.fs_pos == 4
    assert a2.out_of_frame_spans == [(4, 4)]
    assert a2.lost_spans == [(5, 6)]
    assert [s.label for s in a2.substitutions] == ["D3G"]


def test_parse_polars_alleles_sites_and_fixed_variant_detection() -> None:
    calls_df = pl.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "ST": ["ST307", "ST307", "ST14", "ST25"],
            "nt_allele": ["allele_001", "allele_001", "allele_002", "allele_003"],
            "aa_variants": ["D3G", "D3G", "8A>G, 10delA", "V2I, D3G"],
            "ungapped_nt": [
                "ATGGTCGGTAACCTGAAA",
                "ATGGTCGGTAACCTGAAA",
                "ATGGTCGGTTGA",
                "ATGATCGGTAACCTGAAA",
            ],
            "has_fs": [False, False, True, False],
            "has_stop": [False, False, True, False],
            "is_split_or_trunc": [False, False, False, True],
            "n_segments": [1, 1, 1, 2],
            "allele_sig": [
                "0:18:=ATGGTCGGTAACCTGAAA",
                "0:18:=ATGGTCGGTAACCTGAAA",
                "0:18:=...",
                "0:9:=...|9:18:=...",
            ],
        }
    )
    sites_df = pl.DataFrame(
        {
            "site_description": ["N-terminal plug", "N-terminal plug", "ligand-binding site"],
            "signature_accession": ["cd01347", "cd01347", "cd01347"],
            "start": [1, 2, 4],
            "end": [1, 2, 4],
            "residue": ["M", "V", "N"],
        }
    )
    widget = StructureWidget(MINI_CIF, alleles=calls_df, sites=sites_df)
    payload = widget.payload
    assert payload["fixedPositions"] == [3]
    assert payload["totalIsolates"] == 4
    assert len(payload["sites"]) == 2
    assert payload["sites"][0]["name"] == "ligand-binding site"
    assert payload["sites"][0]["kind"] == "pocket"

    fs_al = next(a for a in payload["alleles"] if a["id"] == "allele_002")
    assert fs_al["fsPos"] == 4
    assert fs_al["lostSpans"] == [[4, 6]]

    split_al = next(a for a in payload["alleles"] if a["id"] == "allele_003")
    assert split_al["splitPositions"] == [3, 4]


def test_render_structure_html_offline_and_cdn(tmp_path: Path) -> None:
    zst_path = tmp_path / "mini.cif.zst"
    zst_path.write_bytes(zstd.compress(MINI_CIF.encode()))
    html_offline = HtmlStructure.render(zst_path, standalone=False, cdn=False)
    assert "mountStandalone" in html_offline
    assert "cdn.jsdelivr.net" not in html_offline

    html_cdn = HtmlStructure.render(zst_path, standalone=True, cdn=True)
    assert "<!DOCTYPE html>" in html_cdn
    assert "cdn.jsdelivr.net/npm/3dmol" in html_cdn
