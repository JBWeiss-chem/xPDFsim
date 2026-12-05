"""Version of xPDFsim and how to cite it."""

import os
import re

# Zenodo archives every release of the GitHub repository; the concept DOI stands for all
# versions and resolves to the latest one, whose page lists the DOI of every version
CITATION = {
    "authors": "Weiß, J.-B.",
    "title": "xPDFsim",
    "publisher": "Zenodo",
    "doi": "10.5281/zenodo.17313574",
    "url": "https://github.com/JBWeiss-chem/xPDFsim",
}


def stamp_version(html):
    """The page index.html with the version in its <html> tag (data-version), which the GUI shows
    in its header (server and static build)."""
    return re.sub(r"<html([^>]*)>", lambda m: f'<html{m.group(1)} data-version="{version()}">', html, count=1)


def version():
    """The version of the package: written into the static build (_build_info.py), else from
    pyproject.toml next to the package (a source checkout, whose metadata may be older, e.g. of an
    editable install), else from the installed package's metadata; "unknown" without any."""
    try:
        from ._build_info import VERSION
        return VERSION
    except ImportError:
        pass
    pyproject = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "pyproject.toml")
    try:
        with open(pyproject, encoding="utf-8") as fh:
            text = fh.read()
        match = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M)
        if match and re.search(r'^name\s*=\s*"xPDFsim"', text, re.M):
            return match.group(1)
    except OSError:
        pass
    try:
        from importlib.metadata import PackageNotFoundError, version as package_version
        try:
            return package_version("xPDFsim")
        except PackageNotFoundError:
            pass
    except ImportError:
        pass
    return "unknown"
