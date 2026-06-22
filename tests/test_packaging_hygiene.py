"""Release hygiene guard.

Scans every shipped source/doc file for machine-specific paths, personal
identifiers, and workspace-internal references that must never reach the
public repo. This is a permanent regression guard — keep it green.
"""
from __future__ import annotations

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCAN_DIRS = ("src", "docs", "tests", "examples", ".github")
SCAN_SUFFIXES = (".py", ".md", ".toml", ".sh", ".lmp", ".cfg", ".ini", ".yml", ".yaml",
                 ".ipynb", ".csv", ".json")
SELF = Path(__file__).resolve()

# Substrings that must never appear in a shipped file (case-insensitive).
FORBIDDEN = [
    r"/Users/",
    r"/home/stephenk",
    r"\brrg-",
    r"\bdef-[a-z]",
    r"~/openmpi",
    r"pyKMC-develop",
    r"pykmc_env",
    r"lammps-22Jul2025",
    r"mlip-3-lammps",
    r"\bmylammps\b",
    r"@ontariotechu",
    r"stephen\.kerr",
    r"Co-Authored-By",
    r"\bclaude\b",
    r"\banthropic\b",
    r"\bcolleague\b",
]


def _scan_files():
    seen: set[Path] = set()
    # Repo-root-level files (non-recursive).
    for path in REPO_ROOT.iterdir():
        if path.is_file() and path.suffix in SCAN_SUFFIXES:
            resolved = path.resolve()
            if resolved != SELF:
                seen.add(resolved)
                yield path
    # Recursive scan of SCAN_DIRS.
    for d in SCAN_DIRS:
        root = REPO_ROOT / d
        if not root.exists():
            continue
        for path in root.rglob("*"):
            if path.is_file() and path.suffix in SCAN_SUFFIXES:
                resolved = path.resolve()
                if resolved != SELF and resolved not in seen:
                    seen.add(resolved)
                    yield path


def test_no_forbidden_strings():
    patterns = [(p, re.compile(p, re.IGNORECASE)) for p in FORBIDDEN]
    violations = []
    for path in _scan_files():
        text = path.read_text(encoding="utf-8", errors="ignore")
        for lineno, line in enumerate(text.splitlines(), 1):
            for raw, rx in patterns:
                if rx.search(line):
                    rel = path.relative_to(REPO_ROOT)
                    violations.append(f"{rel}:{lineno}: matches {raw!r}: {line.strip()[:90]}")
    assert not violations, "Forbidden strings in shipped files:\n" + "\n".join(violations)
