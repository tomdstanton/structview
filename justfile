# Pure-Python 3.14 task runner (`just`)

# Default: formatting check, lint, typecheck, and architectural invariants
default: lint arch

# Format Python sources, tests, and scripts with Ruff
fmt:
    .venv/bin/ruff format src tests scripts
    .venv/bin/ruff check --fix src tests scripts

# Check formatting without modifying files
fmt-check:
    .venv/bin/ruff format --check --no-cache src tests scripts

# Run Ruff format check, Ruff linter, and ty static typechecker
lint:
    .venv/bin/ruff format --check --no-cache src tests scripts
    .venv/bin/ruff check --no-cache src tests scripts
    .venv/bin/ty check src tests scripts

# Enforce LOC budgets, zero-byte `__init__.py`, and `ast-grep` structural AST rules
arch:
    .venv/bin/python scripts/check_architecture.py

# Strict documentation build check (`zensical build --clean --strict`)
docs-check:
    .venv/bin/zensical build --clean --strict

# Serve documentation locally with live reload
docs-serve:
    .venv/bin/zensical serve

# Run pytest test suite
test *ARGS:
    .venv/bin/python -m pytest {{ARGS}}

# Full local CI verification gate
ci: lint arch docs-check test
