"""Architecture guardrails enforcing clean internal module boundaries."""

from __future__ import annotations

import ast
from pathlib import Path


def test_no_cross_module_private_imports_in_tsarina():
    """Shared helpers must be given clear public names in the module that owns them.

    Reaching across tsarina modules for leading-underscore private names
    (``from .other import _helper``) indicates a shared internal API that should
    be promoted to a documented public symbol instead of imported privately.
    """
    pkg_dir = Path(__file__).resolve().parent.parent / "tsarina"
    violations: list[str] = []
    for path in sorted(pkg_dir.glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, ast.ImportFrom):
                continue
            if node.level > 0 and node.module:
                for alias in node.names:
                    if alias.name.startswith("_") and not alias.name.startswith("__"):
                        violations.append(
                            f"{path.name}:{node.lineno}: from .{node.module} import {alias.name}"
                        )
            elif node.module and node.module.startswith("tsarina."):
                for alias in node.names:
                    if alias.name.startswith("_") and not alias.name.startswith("__"):
                        violations.append(
                            f"{path.name}:{node.lineno}: from {node.module} import {alias.name}"
                        )
    assert not violations, (
        "Cross-module private underscore imports found in tsarina/:\n"
        + "\n".join(f"  - {v}" for v in violations)
    )
