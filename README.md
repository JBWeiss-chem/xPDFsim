# xPDFsim

Simulation of X-ray, neutron and electron pair distribution functions (PDFs) from CIF files, with an interactive
graphical user interface in the browser. Read the documentation [here](https://xpdfsim.readthedocs.io/en/latest/).

![Basic usage of the graphical user interface of xPDFsim](https://raw.githubusercontent.com/JBWeiss-chem/xPDFsim/main/docs/gui_highlight.gif)

## Features

- Simulation of R(r), ρ(r), g(r), G<sub>K</sub>(r), G(r), D(r), T(r) and N(r), defined as in Peterson *et al.* [(2021)](https://doi.org/10.1107/S1600576720015630)
- X-ray, neutron and electron PDFs, with all element-element partial PDFs
- Peak widths from the displacement parameters of the CIF, with optional correlated motion of bonded atoms and r dependence
- Graphical user interface in the browser with a 3D structure viewer and interactive graphs
- Highlighting of the atom pairs that contribute most to a region of the PDF, with their share of it
- Export of the simulated PDFs to a CSV file
- A methods section for your paper with all parameters, the xPDFsim version and the references

**Try it in the browser:** https://jbweiss-chem.github.io/xPDFsim/ (nothing to install; the calculations
run on your computer, structures are not uploaded). The installed version is faster, works offline and
adds the command line tool.

## Installation

Use the package manager [pip](https://pip.pypa.io/en/stable/) to install xPDFsim. Its only dependency is numpy.

```bash
pip install xPDFsim
```

## Usage

Simulate the PDF of a structure; the result opens in the graphical user interface in your browser:

```bash
xPDFsim example.cif
```

Calculate the neutron G(r) and save it as a CSV file, without opening the browser:

```bash
xPDFsim -p G_r --radiation neutron -o --no-plot example.cif
```

Start the graphical user interface without a file:

```bash
xPDFsim-gui
```

All options are listed with `xPDFsim -h`.

### Static build (no server)

The graphical user interface can also run entirely in the browser, as plain files. This is the version at
https://jbweiss-chem.github.io/xPDFsim/, rebuilt for every release by `.github/workflows/pages.yml`
(one-time setup: Settings > Pages > Source: "GitHub Actions"). To build it yourself:

```bash
xPDFsim-gui --build-static site
```

writes the web app to the folder `site`. The browser runs the Python package itself with
[Pyodide](https://pyodide.org) (Python compiled to WebAssembly) in a Web Worker. Pyodide and numpy
(cached after the first visit) are loaded from the jsDelivr CDN; `--pyodide URL` points to another copy.
The files must be served over HTTP (browsers do not run Web Workers from `file://`); to try the build
locally, run `python -m http.server --directory site` and open http://localhost:8000.

## Contributing

Pull requests are welcome. For major changes, please open an issue first
to discuss what you would like to change.

## License

[GNU GPLv3](https://choosealicense.com/licenses/gpl-3.0/). The bundled three.js is licensed under the MIT
licence; the example structures from the COD are in the public domain.
