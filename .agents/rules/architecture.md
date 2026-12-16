---
trigger: always_on
description: Strict structview 100% class-encapsulated and DAG architectural invariants.
---

# `structview` Architectural Invariants

- **100% class-encapsulated modules — zero floating functions or module globals**:
  - Every function, helper, command, lookup table, and constant in `src/structview/` (excluding `hatch-vcs` `_version.py`) MUST live inside a class (`@dataclass(frozen=True, slots=True)` or a `@final` static namespace class).
  - Never emit module-level `def`s, module-level variable assignments/LUTs, or `global`-mutating callback hooks.
  - Own static constants and lookup tables as `ClassVar` attributes directly on their owning class.
- **Zero `numba` / `llvmlite`**:
  - Never import `numba` or `llvmlite` anywhere in `src/structview/` or `tests/`.
- **Module DAG, structural linting, & file budgets**:
  - Keep all `__init__.py` files `0` bytes (zero `__all__`, shims, or re-exports), zero `if TYPE_CHECKING:` blocks, and zero function-local imports.
  - Keep every `src/structview/**/*.py <= 1,100` LOC and every `tests/**/*.py <= 350` LOC (after `ruff format`).
  - Enforce all file budgets and `sgconfig.yml` AST rules via `just arch` (`scripts/check_architecture.py` + `ast-grep scan`) and `just ci`.
