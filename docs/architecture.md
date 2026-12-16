---
title: Architecture
description: "Class-encapsulated Python 3.14 architecture and structural invariants for structview."
author: Tom Stanton
icon: lucide/layers
---

# Architecture

`structview` follows a strict `100%` class-encapsulated Python `3.14+` architecture enforced mechanically via `just arch` (`scripts/check_architecture.py` + `ast-grep scan`):

- **Zero-byte `__init__.py`**: Package root and subpackage `__init__.py` files remain `0` bytes; callers import concrete symbols directly from their defining module (`structview.<module>`).
- **100% Class Encapsulation**: Every function, command, constant, and lookup table in `src/structview/` lives inside a class (`@dataclass(frozen=True, slots=True)` or a `@final` static namespace class).
- **Strict Top-Level DAG**: Zero function-local `import` statements and zero `if TYPE_CHECKING:` blocks.
- **File Budgets**: Every `src/structview/**/*.py` file stays `<= 1,100` LOC and every `tests/**/*.py` file stays `<= 350` LOC.
