"""The module map in docs/d/D11_module_map* matches the source tree.

Regenerate with ``python scripts/module_map.py`` after adding, renaming or
removing a module or a public name, or after changing a docstring's first sentence.
"""

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("module_map", ROOT / "scripts" / "module_map.py")
module_map = importlib.util.module_from_spec(_spec)
sys.modules["module_map"] = module_map  # dataclasses look the module up by name
_spec.loader.exec_module(module_map)


def test_module_map_is_current():
    pages = module_map.build()
    stale = [str(p.relative_to(ROOT)) for p, text in pages.items()
             if not p.exists() or p.read_text(encoding="utf-8") != text]
    extra = [str(p.relative_to(ROOT)) for p in module_map.PAGES.glob("*.md") if p not in pages]
    assert not stale and not extra, (
        f"module map out of date: {stale + extra}; run python scripts/module_map.py"
    )


def test_every_public_name_is_on_a_page():
    pages = module_map.build()
    text = "".join(pages.values())
    for mod in module_map.read_tree():
        assert f"`{mod.dotted}`" in text, mod.dotted
        for sym in mod.symbols:
            assert f"`{sym.name}`" in text, f"{mod.dotted}.{sym.name}"
