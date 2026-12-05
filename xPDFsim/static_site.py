"""Static build: the GUI as plain files (e.g. for GitHub Pages), without a server.

Written by ``xPDFsim-gui --build-static FOLDER``. The page runs the Python package in the browser
with Pyodide (``static/worker.js``). The folder holds the front end (``static/``, with the
examples) and ``xPDFsim-<hash>.zip`` (the Python modules; the content hash in the name keeps
browsers from using an outdated copy). Pyodide and numpy are loaded from ``pyodide_url``.
"""

import glob
import hashlib
import io
import os
import re
import shutil
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
from .version import stamp_version, version

PYODIDE_URL = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/"


def package_zip():
    """The package's Python modules as zip bytes (reproducible: fixed timestamps), with the
    version of the package in _build_info.py (Pyodide has no metadata of the package)."""
    buf = io.BytesIO()
    entry = lambda name: zipfile.ZipInfo(f"xPDFsim/{name}", date_time=(1980, 1, 1, 0, 0, 0))
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name in sorted(os.listdir(HERE)):
            if name.endswith(".py") and name != "_build_info.py":
                with open(os.path.join(HERE, name), "rb") as fh:
                    z.writestr(entry(name), fh.read(), compress_type=zipfile.ZIP_DEFLATED)
        z.writestr(entry("_build_info.py"), f"VERSION = {version()!r}\n", compress_type=zipfile.ZIP_DEFLATED)
    return buf.getvalue()


def build(out, pyodide_url=PYODIDE_URL):
    """Writes the static site to the folder ``out`` (replaced if it holds a previous build).

    Returns:
        list: The written files, relative to ``out``.
    """
    if not pyodide_url.endswith("/"):
        pyodide_url += "/"
    if os.path.exists(out):
        if not glob.glob(os.path.join(out, "xPDFsim-*.zip")):
            raise ValueError(f"{out} exists and is not a previous static build; choose another folder")
        shutil.rmtree(out)
    shutil.copytree(os.path.join(HERE, "static"), out, ignore=shutil.ignore_patterns(".*", "__pycache__"))
    data = package_zip()
    zname = f"xPDFsim-{hashlib.sha256(data).hexdigest()[:12]}.zip"
    with open(os.path.join(out, zname), "wb") as fh:
        fh.write(data)
    page = os.path.join(out, "index.html")
    with open(page, encoding="utf-8") as fh:
        html = fh.read()
    html, n = re.subn(r"<html([^>]*)>", lambda m: f'<html{m.group(1)} data-mode="static" '
                      f'data-pyodide="{pyodide_url}" data-package="{zname}">', html, count=1)
    if n != 1:
        raise RuntimeError("no <html> tag in static/index.html")
    html = stamp_version(html)
    with open(page, "w", encoding="utf-8") as fh:
        fh.write(html)
    # GitHub Pages: serve the files as they are (no Jekyll processing)
    open(os.path.join(out, ".nojekyll"), "w").close()
    return sorted(os.path.relpath(os.path.join(d, f), out) for d, _, fs in os.walk(out) for f in fs)
