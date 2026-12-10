# Changelog

## 0.2.3

### Fixed

- Publishing to PyPI: the smoke test of the release workflow looked for the csv file names of 0.2.0
  (`9015662_G_r.csv` instead of `9015662_G_r_Qmax25.csv`), so 0.2.1 and 0.2.2 were released on GitHub
  but not on PyPI. 0.2.3 is the first version on PyPI with the changes of both; the package is the
  same as 0.2.2.

## 0.2.2

### Changed (GUI)

- Highlighting: *shown per distance* (box 3) limits the number of pairs drawn of every highlighted
  distance, those nearest to the centre of the shown cells first; at the far right (the default) all are
  drawn. Its steps go up to the number of pairs of the highlighted distances, so every position changes
  the picture, and the legend says how many of them are drawn.
- Highlighting: *rod intensity* (box 3) sets the brightness of the highlighted pairs (1× as before;
  above, they glow in their own colour; below, they get darker).
- *CSV* exports only the curves that are ticked (under Curves or in the plot legend), not all of them.

### Fixed

- The info boxes (ⓘ) with long texts, e.g. Convention, reached outside the window in small windows; they
  now get wider or open beside the icon. The readout of the plot and the atom label of the viewer stay
  inside their panels as well.
- The value of a slider in box 3 could wrap to the next line and change the slider's length.

## 0.2.1

### New

- Peak widths from the displacement parameters of the CIF (`--broadening adp`; GUI box 3; the constant σ stays the default as the simplest and most robust model):
  every pair gets the width σ² = u·(U_i + U_j)·u along its direction, from anisotropic U_ij, B_ij or β_ij
  or isotropic U_iso/B_iso, transformed with the symmetry operations. Sites without displacement
  parameters count with U = σ²/2; the GUI and the command line show a note naming them, and a warning
  when the file has none. Tensors that are not positive definite are rejected with a warning (e.g. the
  misordered U_ij of COD 9015662, rutile). `--broadening constant` keeps the previous constant σ.
- Correlated motion of bonded atoms (`--bond-corr`, GUI box 3, *bonds* ρ₁–₃): the widths of the atoms 1, 2
  and 3 bonds apart (bonds as in the viewer, through the periodic bond network) are σ² = σ'²(1 − ρ_n). This
  sharpens the peaks of bonded atoms in rigid groups, e.g. organic linkers in frameworks with large
  displacement parameters, which δ1/δ2 cannot without making the shortest widths zero.
- r-dependent widths of Jeong *et al.* (as in PDFgui): correlated motion of near neighbours (`--delta1`,
  `--delta2`) and the Q resolution (`--qbroad`), σ² → σ²(1 − δ1/r − δ2/r² + Q_broad² r²); in the GUI
  applied instantly. Where the factor reaches 0, the peaks get the smallest width, 0.02 Å (the output
  grid), and the command line and the GUI warn.
- Electron PDFs (`--radiation electron`, GUI box 3) in the kinematical approximation, with the electron
  form factors f_e(Q) of Lobato & Van Dyck, Acta Cryst. A70, 636 (2014), and their Q dependence treated
  exactly as for X-rays (or the constant f_e(0)). The Mott–Bethe formula applied to the X-ray fits was
  not used: it diverges at low Q and is up to 5 % off below Q = 1 Å⁻¹. As f_e is about 1 Å, ⟨b⟩² of
  electrons is in Å² (10⁸ barn), and D(r), G_K(r) and T(r) in Å² Å⁻² and Å² instead of barn Å⁻² and barn.
- Exact X-ray PDFs with Q-dependent atomic form factors (form factors of Waasmaier & Kirfel, Acta
  Cryst. A51, 416 (1995); exact method of Masson & Thomas, J. Appl. Cryst. 46, 461 (2013)): every
  partial is convolved with the Fourier transform of the Q dependence of its weight up to Q max
  (`--qmax`, default 25 Å⁻¹). This is now the default for X-rays; the previous constant f = Z (b = Z rₑ) can be chosen
  instead (`--form-factors constant`, GUI box 3). With heavy and light atoms, the weights change a lot.
  In the GUI, the form-factor choice is greyed out for the neutron functions. Without termination, h(Q)
  stays at h(Q max) beyond Q max (continuing it periodically, eq. 15a of Masson & Thomas, is exact only
  for terminated partials and adds combs of ghost peaks to narrow peaks).
- Termination ripples of the Fourier transform at Q max, for all radiations (`--termination`).

### Changed (GUI)

- The PDF options are boxes that open and close (Convention, Curves, Broadening, Reciprocal space,
  Highlighting; Convention is open at the start), and the r range is set above the plot.
- *Save methods section* (box 2): a text file with a methods paragraph for a paper with every parameter
  of the PDF on screen, the xPDFsim version, the references (xPDFsim through its Zenodo DOI) and the
  equivalent command line. `xPDFsim -V` prints the version, and the GUI shows it in its header.
- Highlighting: if no distance reaches the minimum share, the strongest ones (at least half the share of
  the strongest, at most four) are shown with a note instead of nothing, e.g. the four Zn–Zn distances
  (5.75–6.12 Å) that make up the broad peak at 6 Å of ZIF-62 with its displacement parameters.

### Fixed

- `-p N_r` with broadening on the command line stopped with a KeyError.

## 0.2.0

### New

- Deuteration for the neutron functions: the percentage of D among the H atoms, in the GUI (box 3,
  per structure, applied instantly) and on the command line (`--deuteration`). The default is the
  natural abundance (0.015 %); the field is disabled for structures without hydrogen.
- Browser version without installation: `xPDFsim-gui --build-static FOLDER` writes the GUI as static
  files that run the Python package in the browser (Pyodide). The workflow `pages.yml` publishes it to
  GitHub Pages for every release: https://jbweiss-chem.github.io/xPDFsim/

## 0.1.0

### New

- Graphical user interface in the browser (`xPDFsim-gui`): CIF upload and drag & drop, 3D structure
  viewer, interactive PDF plot, export as CSV, SVG and PNG. The command line tool shows its result in it.
- All real-space functions of Peterson *et al.*, J. Appl. Cryst. 54, 317 (2021), with the corrigendum:
  R(r), ρ(r), g(r), G<sub>K</sub>(r), G(r), D(r), T(r) and N(r), with Faber–Ziman weighted partials and
  the asymptotes of Table 4 (`-p`).
- Neutron PDFs with coherent scattering lengths (`--radiation neutron`).
- Highlighting of the atom pairs that contribute most to a region of the PDF in the 3D viewer, with their
  share of the area under R(r); chemically nearly identical distances are grouped.
- Ten example structures from the Crystallography Open Database.
- Partial occupancies and mixed sites are shown in the viewer: the occupied slice of a sphere in the
  atom's colour, the unoccupied rest much lighter.
- `--no-plot` to only calculate, e.g. in scripts with `-o`.
- GitHub workflow that publishes a GitHub release on PyPI (trusted publishing).
- Unit tests (`python -m unittest discover tests`), run by a GitHub workflow on every push.

### Changed

- The command line tool shows the result in the browser GUI instead of a bokeh plot.
- Built-in CIF reader instead of pymatgen; the only dependency is numpy (pymatgen, pandas, bokeh and
  scipy are no longer needed).
- The partials in the csv files are ordered by the first appearance of the elements in the CIF file.
- Only CIF files are read.
- Cell list for the neighbour search and a grid for merging sites in the CIF reader: both scale
  linearly with the size of the structure (e.g. 5000 sites: bonds in 0.02 s instead of 18 s).
- The GUI server only answers to loopback host names and refuses calculations requested by other
  web pages.
- A warning for CIF loops whose number of values is not a multiple of their tags.

### Fixed

- Wrong X-ray normalisation when the order of the elements in the structure differed from the formula.
- CIF files with oxidation states, sites shared by several elements, or files with embedded data (e.g.
  the refinement data that Olex2 writes into `_iucr_refine_fcf_details`) could not be read.
- With more than ten element pairs, the partials beyond the tenth were not plotted.
- `-o` wrote the csv file next to the cif file instead of into the current directory, with an extra
  index column.
- Histogram radii are the bin centres instead of the left bin edges.
- Broadening no longer bends the smooth term of the functions (e.g. −⟨b⟩² of G<sub>K</sub>(r),
  −4πρ₀r of G(r)) near r = 0; only the peaks are broadened.
- The broadened functions are no longer rounded to 4 decimals, which set small partials to zero.
- With wide Gaussians, the functions near r max include the peaks beyond it: the histograms go 6σ
  beyond r max (σ is limited to 0.4 Å in the GUI).
- Cells without a volume (e.g. impossible angles) are rejected instead of giving NaN or hanging.
- Quoted values and text fields that start with `_`, `loop_` or `data_` are read as values.
