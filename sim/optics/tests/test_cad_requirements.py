"""cad/requirements.txt lists every package the CAD scripts import (issue #130)."""
import ast
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
PYPI = {"yaml": "pyyaml", "PIL": "pillow", "mpl_toolkits": "matplotlib"}          # import name -> PyPI project name (pypi.org)
OPTIONAL = {"pyamg",                                 # imported in a try block, sim/mech/fe.py
            "intuilathe", "turret"}                         # the IntuiLATHE checkout named by INTUILATHE, cad/gen/cable_lathe.py


def test_requirements_cover_the_imports():
    # Reference: the Python language reference (import statements, read with ast) and the import
    # names on pypi.org; the standard library is sys.stdlib_module_names.
    listed = {ln.split("#")[0].strip().lower() for ln in (ROOT / "cad/requirements.txt").read_text().splitlines()}
    listed.discard("")
    files = list((ROOT / "cad/gen").glob("*.py")) + [f for d in ("sim/optics", "sim/mech") for f in (ROOT / d).rglob("*.py")
                                                     if "tests" not in f.parts]
    own = {f.stem for f in files} | {"sim", "design"}
    need = {}
    for f in files:
        for n in ast.walk(ast.parse(f.read_text())):
            names = [a.name for a in n.names] if isinstance(n, ast.Import) else \
                [n.module] if isinstance(n, ast.ImportFrom) and n.module and not n.level else []
            for m in (x.split(".")[0] for x in names):
                if m not in sys.stdlib_module_names and m not in own and m not in OPTIONAL:
                    need.setdefault(PYPI.get(m, m).lower(), f.name)
    assert not set(need) - listed, {k: need[k] for k in set(need) - listed}
    assert "shapely" in need and "scipy" in need
