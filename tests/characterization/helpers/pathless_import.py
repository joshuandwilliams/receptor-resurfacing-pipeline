"""Load a module from bin/ with bin/ absent from ``sys.path``.

Every Nextflow process runs ``python bin/<script>.py`` inside a container with
no PYTHONPATH, so a script that imports a sibling in bin/ only works because it
first inserts its own directory into ``sys.path``:

    _SCRIPT_DIR = Path(__file__).resolve().parent
    if str(_SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(_SCRIPT_DIR))

Every test imports those modules with bin/ already on the path, which skips the
insert. Loading the file with bin/ removed is the only way to exercise the
branch the cluster actually takes, and it is the branch whose failure mode is a
container-only ImportError that no laptop run reproduces.

`test_cross_summary_v2.py` wrote this by hand first; this is the same thing
factored out so the other seven modules carrying the idiom share one copy.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[3] / "bin"


def import_without_bin_on_path(module_name: str):
    """Exec ``bin/<module_name>.py`` under a private name, bin/ off the path.

    Returns the loaded module. ``sys.path`` and ``sys.modules`` are restored
    before returning, so the normally-imported copy other tests hold is
    untouched.
    """
    source = BIN / f"{module_name}.py"
    assert source.is_file(), f"no such module: {source}"
    private = f"{module_name}__pathless"

    saved_path = list(sys.path)
    sys.path[:] = [p for p in sys.path
                   if p and Path(p).resolve() != BIN.resolve()]
    assert str(BIN) not in sys.path
    try:
        spec = importlib.util.spec_from_file_location(private, source)
        module = importlib.util.module_from_spec(spec)
        sys.modules[private] = module
        spec.loader.exec_module(module)
        inserted = str(BIN) in sys.path
    finally:
        sys.path[:] = saved_path
        sys.modules.pop(private, None)

    assert inserted, f"{module_name} must add its own directory to sys.path"
    return module
