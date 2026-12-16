r"""PDB/mmCIF structure parser and duck-typed allele, frameshift, and site annotation normalizers."""

import gzip
import re
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from compression import zstd
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar, Literal, final

type StructureFormat = Literal["cif", "pdb"]
type InputFormat = Literal["auto", "cif", "mmcif", "pdb"]
type ColorTrack = Literal["plddt", "sites", "variants"]


@final
@dataclass(frozen=True, slots=True)
class ResidueInfo:
    r"""Per-residue metadata extracted from a structure chain.

    Attributes:
        pos: 1-based residue sequence number.
        aa: Single-letter amino-acid code.
        resn: Three-letter residue code from the structure file.
        plddt: B-factor or pLDDT confidence score.
    """

    pos: int
    aa: str
    resn: str
    plddt: float


@final
@dataclass(frozen=True, slots=True)
class Substitution:
    r"""Single amino-acid substitution on an allele.

    Attributes:
        pos: 1-based amino-acid coordinate.
        ref_aa: Reference single-letter residue.
        alt_aa: Alternate single-letter residue.
        label: Compact variant label (for example `"D3G"`).
    """

    pos: int
    ref_aa: str
    alt_aa: str
    label: str

    def to_dict(self) -> dict[str, Any]:
        r"""Serialize this substitution into a frontend JSON dictionary.

        Returns:
            Dictionary with `pos`, `ref`, `alt`, and `label` keys.
        """
        return {"pos": self.pos, "ref": self.ref_aa, "alt": self.alt_aa, "label": self.label}


@final
@dataclass(slots=True)
class AlleleRecord:
    r"""Normalized allele and mutant structural overlay state.

    Attributes:
        id: Allele or sequence identifier.
        count: Number of isolates or observations carrying this allele.
        meta: Auxiliary display metadata label.
        variants_label: Human-readable summary of variant events.
        badges: Status badges such as `"fs"`, `"stop"`, `"split"`, `"trunc"`, or `"del"`.
        substitutions: Pre-frameshift or in-frame amino-acid substitutions.
        fs_pos: Optional 1-based frameshift or premature-stop residue coordinate.
        fs_label: Raw token label associated with the frameshift or premature stop.
        split_positions: 1-based breakpoint positions for split alignments.
        out_of_frame_spans: Inclusive 1-based residue intervals translated out of frame.
        lost_spans: Inclusive 1-based residue intervals missing or truncated downstream.
    """

    # fmt: off
    CODON_TABLE: ClassVar[dict[str, str]] = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
        "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
        "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
        "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }
    # fmt: on

    START_CODONS_11: ClassVar[frozenset[str]] = frozenset({"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"})
    _MISSENSE_RE: ClassVar[re.Pattern[str]] = re.compile(r"^([A-Z\*])(\d+)([A-Z\*])$")
    _NT_INDEL_RE: ClassVar[re.Pattern[str]] = re.compile(r"^(\d+)(?:_(\d+))?(del|ins)([ACGTN]*)$", re.IGNORECASE)
    _COUNT_RE: ClassVar[re.Pattern[str]] = re.compile(r"\d[\d,]*")

    id: str
    count: int = 1
    meta: str = ""
    variants_label: str = ""
    badges: list[str] = field(default_factory=list)
    substitutions: list[Substitution] = field(default_factory=list)
    fs_pos: int | None = None
    fs_label: str = ""
    split_positions: list[int] = field(default_factory=list)
    out_of_frame_spans: list[tuple[int, int]] = field(default_factory=list)
    lost_spans: list[tuple[int, int]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        r"""Serialize this allele record into a frontend JSON dictionary.

        Returns:
            JSON-serializable dictionary matching the 3D viewer allele schema.
        """
        return {
            "id": self.id,
            "count": self.count,
            "meta": self.meta,
            "variantsLabel": self.variants_label,
            "badges": list(self.badges),
            "substitutions": [s.to_dict() for s in self.substitutions],
            "fsPos": self.fs_pos,
            "fsLabel": self.fs_label,
            "splitPositions": list(self.split_positions),
            "outOfFrameSpans": [[a, b] for a, b in self.out_of_frame_spans],
            "lostSpans": [[a, b] for a, b in self.lost_spans],
        }

    @classmethod
    def parse(
        cls,
        alleles: Any,
        *,
        ref_aa: str,
        genetic_code: int = 11,
    ) -> list[AlleleRecord]:
        r"""Normalize duck-typed `AlignmentData` or a Polars/pandas DataFrame into `AlleleRecord` entries.

        Args:
            alleles: Duck-typed alignment (`rows`, `ref_aa`), DataFrame, sequence of mappings, or `None`.
            ref_aa: Reference amino-acid sequence matching the target structure chain.
            genetic_code: NCBI genetic code (`11` bacterial/plastid or `1` standard).

        Returns:
            List of normalized `AlleleRecord` objects ordered by descending count then identifier.

        Raises:
            TypeError: If `alleles` is not a supported alignment or tabular structure.
        """
        if alleles is None:
            return []
        max_pos = len(ref_aa)

        if hasattr(alleles, "rows") and hasattr(alleles, "ref_aa"):
            out: list[AlleleRecord] = []
            for row in alleles.rows:
                badges = [str(b) for b in getattr(row, "badges", ())]
                variants_str = str(getattr(row, "variants", "") or "")
                row_aa = getattr(row, "aa", None)
                count = cls._parse_count_from_meta(str(getattr(row, "meta", "")))
                if "fs" in badges or "stop" in badges:
                    subs, fs_pos, fs_lbl, oof, lost = cls._analyze_frameshift_from_tokens(
                        variants_str,
                        ref_aa,
                        aligned_aa=row_aa,
                        genetic_code=genetic_code,
                    )
                    out.append(
                        cls(
                            id=str(row.id),
                            count=count,
                            meta=str(getattr(row, "meta", "")),
                            variants_label=variants_str,
                            badges=badges,
                            substitutions=subs,
                            fs_pos=fs_pos,
                            fs_label=fs_lbl,
                            out_of_frame_spans=oof,
                            lost_spans=lost,
                        )
                    )
                else:
                    subs = []
                    lost = cls._leading_trailing_gap_spans(row_aa, max_pos) if row_aa else []
                    if lost and "trunc" not in badges:
                        badges = [*badges, "trunc"]
                    if row_aa:
                        for idx, (r_ch, q_ch) in enumerate(zip(ref_aa, row_aa, strict=False), start=1):
                            if q_ch not in ("-", "X") and q_ch != r_ch:
                                subs.append(Substitution(pos=idx, ref_aa=r_ch, alt_aa=q_ch, label=f"{r_ch}{idx}{q_ch}"))
                    out.append(
                        cls(
                            id=str(row.id),
                            count=count,
                            meta=str(getattr(row, "meta", "")),
                            variants_label=variants_str or (", ".join(s.label for s in subs) or "exact"),
                            badges=badges,
                            substitutions=subs,
                            lost_spans=lost,
                        )
                    )
            return out

        rows = cls._to_dicts(alleles)
        if rows is None:
            raise TypeError(f"Unsupported alleles input type: {type(alleles)!r}")
        if not rows:
            return []

        keys = set(rows[0].keys())
        id_col = next((c for c in ("nt_allele", "allele_id", "allele", "id", "sample") if c in keys), next(iter(keys)))
        var_col = next((c for c in ("aa_variants", "variants", "mutation", "aa_profile") if c in keys), None)
        nt_col = next((c for c in ("ungapped_nt", "nt", "seq") if c in keys), None)
        count_col = next((c for c in ("count", "n_isolates", "n_hits", "n") if c in keys), None)

        grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for r in rows:
            grouped[str(r[id_col])].append(r)

        records: list[AlleleRecord] = []
        for aid, grp in grouped.items():
            first = grp[0]
            count = int(first[count_col]) if (count_col and first.get(count_col) is not None) else len(grp)
            has_fs = any(bool(g.get("has_fs")) for g in grp)
            has_stop = any(bool(g.get("has_stop")) for g in grp)
            is_deleted = any(bool(g.get("is_deleted")) or g.get("n_segments") == 0 for g in grp)
            is_split = not is_deleted and any(
                bool(g.get("is_split_or_trunc")) or int(g.get("n_segments") or 1) > 1 for g in grp
            )
            variants_str = str(first.get(var_col) or "") if var_col else ""
            ungapped_nt = str(first.get(nt_col) or "") if nt_col else None

            badges = []
            if is_deleted:
                badges.append("del")
            if has_fs:
                badges.append("fs")
            if has_stop:
                badges.append("stop")
            if is_split:
                badges.append("split" if int(first.get("n_segments") or 1) > 1 else "trunc")

            sts = sorted({str(g["ST"]) for g in grp if g.get("ST")})
            samples = sorted({str(g["sample"]) for g in grp if g.get("sample")})
            meta_parts = [f"n={count}"]
            if sts:
                st_preview = ", ".join(sts[:2]) + (f" +{len(sts) - 2}" if len(sts) > 2 else "")
                meta_parts.append(st_preview)
            if count == 1 and samples and samples[0] != aid:
                meta_parts.append(samples[0])
            meta_str = " • ".join(meta_parts)

            if is_deleted:
                records.append(
                    cls(
                        id=aid,
                        count=count,
                        meta=meta_str,
                        variants_label="whole-gene deletion",
                        badges=badges,
                        lost_spans=[(1, max_pos)] if max_pos > 0 else [],
                    )
                )
            elif has_fs or has_stop:
                subs, fs_pos, fs_lbl, oof, lost = cls._analyze_frameshift_from_tokens(
                    variants_str,
                    ref_aa,
                    ungapped_nt=ungapped_nt,
                    genetic_code=genetic_code,
                )
                records.append(
                    cls(
                        id=aid,
                        count=count,
                        meta=meta_str,
                        variants_label=variants_str,
                        badges=badges,
                        substitutions=subs,
                        fs_pos=fs_pos,
                        fs_label=fs_lbl,
                        out_of_frame_spans=oof,
                        lost_spans=lost,
                    )
                )
            else:
                subs = []
                for tok in [t.strip() for t in variants_str.removeprefix("LOF:").split(",") if t.strip()]:
                    m_aa = cls._MISSENSE_RE.match(tok)
                    if m_aa:
                        p = int(m_aa.group(2))
                        if 1 <= p <= max_pos:
                            subs.append(Substitution(pos=p, ref_aa=m_aa.group(1), alt_aa=m_aa.group(3), label=tok))
                split_positions: list[int] = []
                lost_spans: list[tuple[int, int]] = []
                raw_sig = str(first.get("allele_sig") or "")
                if is_split and raw_sig and ":" in raw_sig:
                    covered = [False] * (max_pos + 1)
                    seg_bounds: list[tuple[int, int]] = []
                    for part in raw_sig.split("|"):
                        pieces = part.split(":", 2)
                        if len(pieces) >= 2 and pieces[0].isdigit() and pieces[1].isdigit():
                            nt_s, nt_e = int(pieces[0]), int(pieces[1])
                            aa_s = max(1, nt_s // 3 + 1)
                            aa_e = min(max_pos, (nt_e + 2) // 3)
                            seg_bounds.append((aa_s, aa_e))
                            for p in range(aa_s, aa_e + 1):
                                covered[p] = True
                    for aa_s, aa_e in seg_bounds:
                        if aa_s > 1:
                            split_positions.append(aa_s)
                        if aa_e < max_pos:
                            split_positions.append(aa_e)
                    split_positions = sorted(set(split_positions))
                    cur_s: int | None = None
                    for p in range(1, max_pos + 1):
                        if not covered[p] and cur_s is None:
                            cur_s = p
                        elif covered[p] and cur_s is not None:
                            lost_spans.append((cur_s, p - 1))
                            cur_s = None
                    if cur_s is not None:
                        lost_spans.append((cur_s, max_pos))
                elif is_split and ungapped_nt and 0 < len(ungapped_nt) < max_pos * 3:
                    approx_break = max(1, min(max_pos, max_pos - (len(ungapped_nt) // 3) + 1))
                    split_positions.append(approx_break)
                records.append(
                    cls(
                        id=aid,
                        count=count,
                        meta=meta_str,
                        variants_label=variants_str or "exact",
                        badges=badges,
                        substitutions=subs,
                        split_positions=split_positions,
                        lost_spans=lost_spans,
                    )
                )

        records.sort(key=lambda r: (-r.count, r.id))
        return records

    @staticmethod
    def _to_dicts(obj: Any) -> list[dict[str, Any]] | None:
        if hasattr(obj, "to_dicts") and callable(obj.to_dicts):
            return list(obj.to_dicts())
        if hasattr(obj, "to_dict") and callable(obj.to_dict):
            try:
                recs = obj.to_dict("records")
                if isinstance(recs, list):
                    return recs
            except TypeError:
                pass
        if (
            isinstance(obj, Sequence)
            and not isinstance(obj, (str, bytes))
            and (len(obj) == 0 or isinstance(obj[0], Mapping))
        ):
            return [dict(x) for x in obj]
        return None

    @classmethod
    def _parse_count_from_meta(cls, meta: str) -> int:
        m = cls._COUNT_RE.search(meta or "")
        if not m:
            return 1
        try:
            return max(1, int(m.group(0).replace(",", "")))
        except ValueError:
            return 1

    @staticmethod
    def _leading_trailing_gap_spans(aa_seq: str, max_pos: int) -> list[tuple[int, int]]:
        spans: list[tuple[int, int]] = []
        n = min(len(aa_seq), max_pos)
        i = 0
        while i < n and aa_seq[i] == "-":
            i += 1
        if i > 0:
            spans.append((1, i))
        j = n - 1
        while j >= i and aa_seq[j] == "-":
            j -= 1
        if j < n - 1:
            spans.append((j + 2, max_pos))
        elif n < max_pos:
            spans.append((n + 1, max_pos))
        return spans

    @classmethod
    def _translate_codon(cls, codon: str, *, genetic_code: int = 11, is_init: bool = False) -> str:
        c = codon.upper()
        if len(c) != 3 or "-" in c:
            return "X"
        if is_init and genetic_code == 11 and c in cls.START_CODONS_11:
            return "M"
        return cls.CODON_TABLE.get(c, "X")

    @classmethod
    def _analyze_frameshift_from_tokens(
        cls,
        variants_str: str,
        ref_aa: str,
        *,
        aligned_aa: str | None = None,
        ungapped_nt: str | None = None,
        genetic_code: int = 11,
    ) -> tuple[list[Substitution], int | None, str, list[tuple[int, int]], list[tuple[int, int]]]:
        max_pos = len(ref_aa)
        tokens = [t.strip() for t in (variants_str or "").split(",") if t.strip()]
        fs_nt_pos: int | None = None
        fs_tok_label = ""
        subs: list[Substitution] = []

        for tok in tokens:
            m_indel = cls._NT_INDEL_RE.match(tok)
            if m_indel:
                nt_p = int(m_indel.group(1))
                ref_or_alt = m_indel.group(4) or ""
                span = (
                    int(m_indel.group(2)) - nt_p + 1
                    if (m_indel.group(3).lower() == "del" and m_indel.group(2) and not ref_or_alt)
                    else len(ref_or_alt)
                )
                if span == 0 or span % 3 != 0:
                    if fs_nt_pos is None or nt_p < fs_nt_pos:
                        fs_nt_pos = nt_p
                        fs_tok_label = tok

        fs_pos = ((fs_nt_pos - 1) // 3 + 1) if fs_nt_pos is not None else None

        translated_aa = aligned_aa
        if not translated_aa and ungapped_nt:
            n_codons = len(ungapped_nt) // 3
            translated_aa = "".join(
                cls._translate_codon(ungapped_nt[3 * i : 3 * i + 3], genetic_code=genetic_code, is_init=(i == 0))
                for i in range(n_codons)
            )

        if fs_pos is None and translated_aa:
            for idx, (_r_ch, q_ch) in enumerate(zip(ref_aa, translated_aa, strict=False), start=1):
                if q_ch == "*":
                    fs_pos = idx
                    fs_tok_label = f"stop@{idx}"
                    break

        upper_bound = fs_pos if fs_pos is not None else (max_pos + 1)
        if translated_aa:
            for idx in range(1, min(upper_bound, len(translated_aa) + 1, max_pos + 1)):
                q_ch = translated_aa[idx - 1]
                r_ch = ref_aa[idx - 1]
                if q_ch not in ("-", "*", "X") and q_ch != r_ch:
                    subs.append(Substitution(pos=idx, ref_aa=r_ch, alt_aa=q_ch, label=f"{r_ch}{idx}{q_ch}"))
        else:
            for tok in tokens:
                m_aa = cls._MISSENSE_RE.match(tok)
                if m_aa and int(m_aa.group(2)) < upper_bound:
                    p = int(m_aa.group(2))
                    subs.append(Substitution(pos=p, ref_aa=m_aa.group(1), alt_aa=m_aa.group(3), label=tok))

        out_of_frame: list[tuple[int, int]] = []
        lost: list[tuple[int, int]] = []
        if fs_pos is not None and fs_pos <= max_pos:
            stop_pos: int | None = None
            if translated_aa:
                for idx in range(fs_pos, min(len(translated_aa), max_pos) + 1):
                    if translated_aa[idx - 1] == "*":
                        stop_pos = idx
                        break
            if stop_pos is not None:
                if stop_pos > fs_pos:
                    out_of_frame.append((fs_pos, stop_pos - 1))
                if stop_pos <= max_pos:
                    lost.append((stop_pos, max_pos))
            else:
                lost.append((fs_pos, max_pos))

        return subs, fs_pos, fs_tok_label, out_of_frame, lost


@final
@dataclass(slots=True)
class SiteGroup:
    r"""Grouped functional site or domain annotation track (for example InterProScan or CDD).

    Attributes:
        name: Human-readable site or domain name.
        accession: Source database accession identifier.
        positions: Sorted 1-based residue positions belonging to this site.
        color: Hex color string assigned to this track.
        kind: Track display classification (`"pocket"` or `"domain"`).
    """

    SITE_PALETTE: ClassVar[tuple[str, ...]] = ("#e11d48", "#0d9488", "#7c3aed", "#d97706", "#2563eb", "#059669")

    name: str
    accession: str
    positions: list[int]
    color: str
    kind: Literal["pocket", "domain"]

    def to_dict(self) -> dict[str, Any]:
        r"""Serialize this site track into a frontend JSON dictionary.

        Returns:
            Dictionary with `name`, `accession`, `positions`, `color`, and `kind` keys.
        """
        return {
            "name": self.name,
            "accession": self.accession,
            "positions": list(self.positions),
            "color": self.color,
            "kind": self.kind,
        }

    @classmethod
    def parse(cls, sites: Any) -> list[SiteGroup]:
        r"""Normalize a site/domain annotation DataFrame or list of mappings into `SiteGroup` tracks.

        Args:
            sites: DataFrame, sequence of mappings with residue coordinates, or `None`.

        Returns:
            Ordered list of `SiteGroup` annotation tracks prioritizing compact pockets before broad domains.

        Raises:
            TypeError: If `sites` is not a supported tabular or sequence-of-mappings input.
            ValueError: If no recognized residue position column is present.
        """
        if sites is None:
            return []
        rows = AlleleRecord._to_dicts(sites)
        if rows is None:
            raise TypeError(f"Unsupported sites input type: {type(sites)!r}")
        if not rows:
            return []

        keys = set(rows[0].keys())
        start_col = next((c for c in ("start", "aa_pos", "pos", "begin", "resi") if c in keys), None)
        if start_col is None:
            raise ValueError(f"Could not find residue position column in site annotations ({sorted(keys)}).")
        end_col = next((c for c in ("end", "stop", "finish") if c in keys), start_col)
        label_candidates = ("site_description", "description", "label", "name", "category", "feature", "signature_name")
        name_col = next((c for c in label_candidates if c in keys), None)
        acc_col = next((c for c in ("signature_accession", "accession", "source", "library") if c in keys), None)

        buckets: dict[str, set[int]] = defaultdict(set)
        acc_by_name: dict[str, str] = {}
        order: list[str] = []

        for r in rows:
            if r.get(start_col) is None:
                continue
            s = int(r[start_col])
            e = int(r[end_col]) if r.get(end_col) is not None else s
            name = str(r.get(name_col) or "Annotated site") if name_col else "Annotated site"
            if name not in buckets:
                order.append(name)
            for pos in range(min(s, e), max(s, e) + 1):
                buckets[name].add(pos)
            if acc_col and r.get(acc_col) and name not in acc_by_name:
                acc_by_name[name] = str(r[acc_col])

        order.sort(key=lambda nm: (len(buckets[nm]) > 15, nm.lower()))
        groups: list[SiteGroup] = []
        for idx, nm in enumerate(order):
            positions = sorted(buckets[nm])
            is_pocket = len(positions) <= 15 or any(
                k in nm.lower() for k in ("ligand", "binding", "active", "catalytic")
            )
            groups.append(
                cls(
                    name=nm,
                    accession=acc_by_name.get(nm, ""),
                    positions=positions,
                    color=cls.SITE_PALETTE[idx % len(cls.SITE_PALETTE)],
                    kind="pocket" if is_pocket else "domain",
                )
            )
        return groups


@final
@dataclass(slots=True)
class StructureData:
    r"""Normalized 3D structure with per-residue coordinates, sequence, and payload serialization.

    Attributes:
        structure_text: Raw PDB or mmCIF coordinate text.
        fmt: Detected structure format (`"cif"` or `"pdb"`).
        chain: Active polymer chain identifier.
        chains: Ordered list of polymer chain identifiers discovered in the structure.
        residues: Ordered per-residue metadata for `chain`.
        title: Display title for the structure.
    """

    VALID_COLOR_TRACKS: ClassVar[frozenset[str]] = frozenset({"plddt", "sites", "variants"})
    AA3_TO_1: ClassVar[dict[str, str]] = {
        "ALA": "A",
        "ARG": "R",
        "ASN": "N",
        "ASP": "D",
        "CYS": "C",
        "GLN": "Q",
        "GLU": "E",
        "GLY": "G",
        "HIS": "H",
        "ILE": "I",
        "LEU": "L",
        "LYS": "K",
        "MET": "M",
        "MSE": "M",
        "PHE": "F",
        "PRO": "P",
        "SER": "S",
        "THR": "T",
        "TRP": "W",
        "TYR": "Y",
        "VAL": "V",
        "SEC": "U",
        "PYL": "O",
    }
    _CIF_TOKEN_RE: ClassVar[re.Pattern[str]] = re.compile(r"""'(?:[^']*)'|"(?:[^"]*)"|\S+""")

    structure_text: str
    fmt: StructureFormat
    chain: str
    chains: list[str]
    residues: list[ResidueInfo]
    title: str = ""

    @property
    def sequence(self) -> str:
        r"""Single-letter amino-acid sequence for the selected polymer chain."""
        return "".join(r.aa for r in self.residues)

    @property
    def max_pos(self) -> int:
        r"""Maximum 1-based residue coordinate present in the selected chain."""
        return max((r.pos for r in self.residues), default=0)

    @classmethod
    def load(
        cls,
        source: StructureData | Path | str | bytes,
        *,
        fmt: InputFormat = "auto",
        chain: str | None = None,
        title: str = "",
    ) -> StructureData:
        r"""Load a PDB or mmCIF structure from a path (`.pdb`, `.cif`, `.gz`, `.zst`), raw text, or bytes.

        Args:
            source: Existing `StructureData`, file path, raw PDB/mmCIF text, or raw/compressed bytes.
            fmt: Explicit format override (`"auto"`, `"cif"`, `"mmcif"`, or `"pdb"`).
            chain: Optional chain identifier to select (defaults to the first polymer chain).
            title: Optional heading override for the structure.

        Returns:
            Parsed `StructureData` instance.

        Raises:
            TypeError: If `source` is not a supported structure input type.
            ValueError: If no polymer ATOM records or required mmCIF columns are found.
        """
        if isinstance(source, StructureData):
            return source

        suffixes: list[str] = []
        inferred_title = title
        if isinstance(source, bytes):
            text = cls._decompress_bytes(source)
        elif isinstance(source, Path):
            suffixes = source.suffixes
            text = cls._decompress_bytes(source.read_bytes(), suffixes)
            inferred_title = inferred_title or source.name
        elif isinstance(source, str):
            is_multiline = "\n" in source or source.lstrip().startswith(("data_", "ATOM  ", "HEADER", "loop_"))
            p = None if is_multiline else Path(source)
            if p is not None and p.is_file():
                suffixes = p.suffixes
                text = cls._decompress_bytes(p.read_bytes(), suffixes)
                inferred_title = inferred_title or p.name
            else:
                text = source
        else:
            raise TypeError(f"Unsupported structure source type: {type(source)!r}")

        lower_sfx = {s.lower() for s in suffixes}
        if fmt in ("cif", "mmcif"):
            resolved_fmt: StructureFormat = "cif"
        elif fmt == "pdb":
            resolved_fmt = "pdb"
        elif ".cif" in lower_sfx or ".mmcif" in lower_sfx or "_atom_site." in text or text.lstrip().startswith("data_"):
            resolved_fmt = "cif"
        else:
            resolved_fmt = "pdb"

        if resolved_fmt == "cif":
            chosen_chain, chains, residues = cls._parse_cif_residues(text, chain)
        else:
            chosen_chain, chains, residues = cls._parse_pdb_residues(text, chain)

        return cls(
            structure_text=text,
            fmt=resolved_fmt,
            chain=chosen_chain,
            chains=chains,
            residues=residues,
            title=inferred_title or f"Chain {chosen_chain}",
        )

    def to_payload(
        self,
        *,
        alleles: Iterable[AlleleRecord] = (),
        sites: Iterable[SiteGroup] = (),
        title: str = "",
    ) -> dict[str, Any]:
        r"""Assemble the complete JSON state payload shared by `StructureWidget` and `HtmlStructure.render`.

        Args:
            alleles: Normalized `AlleleRecord` entries to map onto residue positions.
            sites: Normalized `SiteGroup` tracks to overlay on the structure.
            title: Optional heading override for the viewer payload.

        Returns:
            JSON-serializable viewer state payload dictionary.
        """
        allele_list = list(alleles)
        site_list = list(sites)
        total_isolates = sum(a.count for a in allele_list) or 1

        mut_counts: dict[int, int] = defaultdict(int)
        mut_labels: dict[int, dict[str, int]] = defaultdict(lambda: defaultdict(int))
        for al in allele_list:
            for sub in al.substitutions:
                mut_counts[sub.pos] += al.count
                mut_labels[sub.pos][sub.label] += al.count
            if al.fs_pos is not None:
                mut_counts[al.fs_pos] += al.count
                lbl = f"fs:{al.fs_label}" if al.fs_label else f"fs@{al.fs_pos}"
                mut_labels[al.fs_pos][lbl] += al.count
            for sp in al.split_positions:
                mut_counts[sp] += al.count
                mut_labels[sp][f"split@{sp}"] += al.count

        fixed_positions: list[int] = []
        residues_payload: list[dict[str, Any]] = []
        for res in self.residues:
            cnt = mut_counts.get(res.pos, 0)
            freq = (cnt / total_isolates) if allele_list else 0.0
            is_fixed = bool(allele_list) and cnt >= total_isolates and total_isolates > 1
            if is_fixed:
                fixed_positions.append(res.pos)
            summary = ", ".join(
                f"{lbl} ({n})" for lbl, n in sorted(mut_labels[res.pos].items(), key=lambda kv: -kv[1])[:4]
            )
            residues_payload.append(
                {
                    "pos": res.pos,
                    "aa": res.aa,
                    "resn": res.resn,
                    "plddt": round(res.plddt, 2),
                    "varCount": cnt,
                    "varFreq": round(freq, 5),
                    "isFixed": is_fixed,
                    "varSummary": summary,
                }
            )

        return {
            "title": title or self.title,
            "format": self.fmt,
            "chain": self.chain,
            "structureText": self.structure_text,
            "totalIsolates": total_isolates if allele_list else 0,
            "fixedPositions": fixed_positions,
            "residues": residues_payload,
            "sites": [s.to_dict() for s in site_list],
            "alleles": [a.to_dict() for a in allele_list],
        }

    @staticmethod
    def _decompress_bytes(raw: bytes, suffixes: Sequence[str] = ()) -> str:
        lower_sfx = [s.lower() for s in suffixes]
        if raw[:2] == b"\x1f\x8b" or ".gz" in lower_sfx:
            raw = gzip.decompress(raw)
        elif raw[:4] == b"\x28\xb5\x2f\xfd" or ".zst" in lower_sfx:
            raw = zstd.decompress(raw)
        return raw.decode("utf-8", errors="replace")

    @classmethod
    def _tokenize_cif_line(cls, line: str) -> list[str]:
        out: list[str] = []
        for tok in cls._CIF_TOKEN_RE.findall(line):
            if len(tok) >= 2 and tok[0] in ("'", '"') and tok[-1] == tok[0]:
                out.append(tok[1:-1])
            else:
                out.append(tok)
        return out

    @classmethod
    def _parse_cif_residues(cls, text: str, target_chain: str | None) -> tuple[str, list[str], list[ResidueInfo]]:
        lines = text.splitlines()
        n_lines = len(lines)
        idx = 0
        atom_headers: list[str] = []
        atom_rows: list[list[str]] = []

        while idx < n_lines:
            stripped = lines[idx].strip()
            if stripped == "loop_":
                idx += 1
                headers: list[str] = []
                while idx < n_lines and lines[idx].lstrip().startswith("_"):
                    headers.append(lines[idx].strip())
                    idx += 1
                if headers and headers[0].startswith("_atom_site."):
                    atom_headers = headers
                    n_cols = len(headers)
                    buf: list[str] = []
                    while idx < n_lines:
                        s = lines[idx].strip()
                        if not s or s.startswith("#"):
                            idx += 1
                            continue
                        if s == "loop_" or s.startswith("_") or s.startswith("data_"):
                            break
                        if s.startswith(";"):
                            idx += 1
                            multi: list[str] = []
                            while idx < n_lines and not lines[idx].startswith(";"):
                                multi.append(lines[idx])
                                idx += 1
                            buf.append("\n".join(multi))
                            idx += 1
                            continue
                        buf.extend(cls._tokenize_cif_line(s))
                        while len(buf) >= n_cols:
                            atom_rows.append(buf[:n_cols])
                            buf = buf[n_cols:]
                        idx += 1
                    break
            idx += 1

        if not atom_headers:
            raise ValueError("No `_atom_site` loop found in mmCIF structure.")

        col_idx = {h.split(".", 1)[1]: i for i, h in enumerate(atom_headers)}
        i_group = col_idx.get("group_PDB")
        i_atom = col_idx.get("label_atom_id") or col_idx.get("auth_atom_id")
        i_comp = col_idx.get("label_comp_id") or col_idx.get("auth_comp_id")
        i_chain = col_idx.get("auth_asym_id") if "auth_asym_id" in col_idx else col_idx.get("label_asym_id")
        i_seq = col_idx.get("auth_seq_id") if "auth_seq_id" in col_idx else col_idx.get("label_seq_id")
        i_bfac = col_idx.get("B_iso_or_equiv")
        i_model = col_idx.get("pdbx_PDB_model_num")

        if i_comp is None or i_chain is None or i_seq is None:
            raise ValueError("mmCIF `_atom_site` is missing required residue/chain columns.")

        chains_order: list[str] = []
        seen_chains: set[str] = set()
        by_chain: dict[str, dict[int, tuple[ResidueInfo, bool]]] = defaultdict(dict)
        first_model: str | None = None

        for row in atom_rows:
            if i_group is not None and row[i_group] != "ATOM":
                continue
            if i_model is not None:
                mnum = row[i_model]
                if first_model is None:
                    first_model = mnum
                elif mnum != first_model:
                    continue
            ch = row[i_chain]
            seq_str = row[i_seq]
            if seq_str in (".", "?"):
                continue
            try:
                pos = int(seq_str)
            except ValueError:
                continue
            comp = row[i_comp].upper()
            aa = cls.AA3_TO_1.get(comp, "X")
            atom_name = row[i_atom] if i_atom is not None else ""
            is_ca = atom_name == "CA"
            bfac = 0.0
            if i_bfac is not None:
                try:
                    bfac = float(row[i_bfac])
                except ValueError:
                    bfac = 0.0

            if ch not in seen_chains:
                seen_chains.add(ch)
                chains_order.append(ch)
            existing = by_chain[ch].get(pos)
            if existing is None or (is_ca and not existing[1]):
                by_chain[ch][pos] = (ResidueInfo(pos=pos, aa=aa, resn=comp, plddt=bfac), is_ca)

        if not chains_order:
            raise ValueError("No polymer ATOM records found in mmCIF structure.")
        chosen = target_chain if (target_chain in by_chain) else chains_order[0]
        residues = [by_chain[chosen][p][0] for p in sorted(by_chain[chosen])]
        return chosen, chains_order, residues

    @classmethod
    def _parse_pdb_residues(cls, text: str, target_chain: str | None) -> tuple[str, list[str], list[ResidueInfo]]:
        chains_order: list[str] = []
        seen_chains: set[str] = set()
        by_chain: dict[str, dict[int, tuple[ResidueInfo, bool]]] = defaultdict(dict)

        for line in text.splitlines():
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            atom_name = line[12:16].strip()
            comp = line[17:20].strip().upper()
            ch = line[21:22].strip() or "A"
            try:
                pos = int(line[22:26].strip())
            except ValueError:
                continue
            try:
                bfac = float(line[60:66].strip())
            except ValueError:
                bfac = 0.0
            aa = cls.AA3_TO_1.get(comp, "X")
            is_ca = atom_name == "CA"
            if ch not in seen_chains:
                seen_chains.add(ch)
                chains_order.append(ch)
            existing = by_chain[ch].get(pos)
            if existing is None or (is_ca and not existing[1]):
                by_chain[ch][pos] = (ResidueInfo(pos=pos, aa=aa, resn=comp, plddt=bfac), is_ca)

        if not chains_order:
            raise ValueError("No polymer ATOM records found in PDB structure.")
        chosen = target_chain if (target_chain in by_chain) else chains_order[0]
        residues = [by_chain[chosen][p][0] for p in sorted(by_chain[chosen])]
        return chosen, chains_order, residues
