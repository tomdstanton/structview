# Changelog

All notable changes to `structview` will be documented in this file.

## [Unreleased]

- Migrated to the Python `3.14+` `python-template` stack (`hatch-vcs`, `ruff`, `ty`, `prek`, `ast-grep` architecture enforcement, `zensical` + `api-autonav` + `llmstxt` docs, `justfile`, and GitHub Actions CI/Docs/Release workflows).
- Refactored `src/structview/` to 100% class-encapsulated modules (`StructureData`, `ResidueInfo`, `Substitution`, `AlleleRecord`, `SiteGroup`, `HtmlStructure`, `StructureWidget`) with a `0`-byte `__init__.py` and `py.typed`.
- Standardized licensing to `GPL-3.0-only`.

## 0.1.0

- Initial release of `structview` with `StructureWidget`, zero-CDN standalone HTML rendering, PDB/mmCIF parsing, allele/frameshift structural overlays, and functional site tracks.
