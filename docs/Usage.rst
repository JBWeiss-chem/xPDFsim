############
Usage
############

xPDFsim can be used from the command line and with a graphical user interface (GUI) that runs in your
browser. Both use the same calculation; the functions are explained in the Introduction.

************
Command line
************

Simulate the PDF of a structure by opening a terminal in the folder of your cif file (here *example.cif*) and typing:

.. code-block::

    xPDFsim example.cif

This calculates the PDF and shows it, together with the structure, in the graphical user interface, which opens in your default browser with the settings of the command line; press Ctrl+C in the terminal to stop it. All options are listed with:

.. code-block::

    xPDFsim -h

.. list-table::
   :header-rows: 1

   * - Option
     - Meaning
     - Default
   * - ``-p``, ``--pdf_type``
     - Function: ``G_r``, ``g_r``, ``D_r``, ``GK_r``, ``R_r``, ``rho_r``, ``T_r`` or ``N_r`` (see the Introduction)
     - ``g_r``
   * - ``--radiation``
     - ``xray``, ``neutron`` or ``electron``: the scattering lengths that weight the atom pairs
     - ``xray``
   * - ``--deuteration``
     - Neutrons: percentage of D among the H atoms. The scattering length of H changes linearly from natural hydrogen to D (0: pure :sup:`1`\ H); sites given as D in the cif file stay D
     - 0.015 (natural abundance)
   * - ``--form-factors``
     - X-rays and electrons: ``Q`` weights the atom pairs with the :math:`Q`-dependent form factors :math:`f(Q)` or :math:`f_\mathrm{e}(Q)` up to ``--qmax``; ``constant`` uses their values at :math:`Q = 0` at all :math:`Q`, i.e. :math:`b = Z r_\mathrm{e}` for X-rays and :math:`b = f_\mathrm{e}(0)` for electrons (see the Introduction)
     - ``Q``
   * - ``--termination``
     - Include the termination ripples of a Fourier transform up to ``--qmax`` (all radiations)
     - off
   * - ``--qmax``
     - Maximum :math:`Q` in Å\ :sup:`-1` of the form factors :math:`f(Q)` and of ``--termination`` (at most 75.4)
     - 25
   * - ``-r``, ``--r_max``
     - Maximum distance in Å
     - 20
   * - ``--broadening``
     - Widths of the peaks: ``constant`` the width ``--sigma`` for every pair, ``adp`` from the displacement parameters of both atoms in the cif file (see the Introduction)
     - ``constant``
   * - ``-V``, ``--version``
     - Print the version and exit
     -
   * - ``-s``, ``--sigma``
     - Standard deviation of the Gaussian peaks in Å: of every pair with ``--broadening constant``, else of the pairs of atoms without displacement parameters (they count with :math:`U_\mathrm{iso} = \sigma^2/2`)
     - 0.1
   * - ``--bond-corr``
     - Correlation coefficients :math:`\rho_1, \rho_2, \rho_3` of the motion of atoms 1, 2 and 3 bonds apart (one to three values, at least 0 and below 1; missing ones are 0): their widths are :math:`\sigma^2 = \sigma'^2 (1 - \rho_n)`, e.g. ``--bond-corr 0.9 0.8 0.7`` (see the Introduction)
     - none
   * - ``--delta1``, ``--delta2``, ``--qbroad``
     - r dependence of the widths, :math:`\sigma^2 = \sigma'^2 (1 - \delta_1/r - \delta_2/r^2 + Q_\mathrm{broad}^2 r^2)` as in PDFgui, in Å, Å\ :sup:`2` and Å\ :sup:`-1`
     - 0
   * - ``-his``, ``--histogram``
     - Use the raw histogram instead of the broadened function
     - off
   * - ``-b``, ``--bin_width``
     - Width of the histogram bins in Å; rarely worth changing, it should be clearly smaller than σ
     - 0.01
   * - ``-o``, ``--output``
     - Save the function and its partials as a csv file in the current directory
     - off
   * - ``--no-plot``
     - Do not open the browser, e.g. in scripts that only save csv files
     - off

For example, this saves the neutron :math:`G(r)` without opening the browser:

.. code-block::

    xPDFsim -p G_r --radiation neutron -o --no-plot example.cif

The csv file is named after the cif file, the function and, for neutrons and electrons, ``_neutron`` or ``_electron``, e.g. *example_G_r_neutron.csv*; with a deuteration other than the natural one, it is added, e.g. *example_G_r_neutron_D100.csv*; X-ray and electron functions get ``_Qmax`` with the :math:`Q_\mathrm{max}` of the form factors (e.g. *example_G_r_Qmax25.csv*) or ``_constf`` with the constant :math:`f(0)`; ``_adp`` marks widths from the displacement parameters of the cif file (only when it contains any), ``_bc`` followed by the correlations (e.g. ``_bc0.9-0.8-0.7``) marks ``--bond-corr``, and ``_d1``, ``_d2`` and ``_qb`` followed by the value mark :math:`\delta_1`, :math:`\delta_2` and :math:`Q_\mathrm{broad}` other than 0 (e.g. *example_G_r_adp_d11.5_Qmax25.csv*); ``_term`` is added for the termination ripples (e.g. *example_G_r_neutron_term_Qmax25.csv*). Its columns are the distance ``radii`` (in Å), one column per element pair (the partials, which add up to the total) and ``total``. The unit of the values is printed with the file name; for electrons, Å\ :sup:`2` takes the place of barn (see the Introduction). The broadened functions are given on a grid of 0.02 Å up to r max, the histograms at the bin centres. Note that on file systems that do not distinguish upper and lower case (the default on macOS and Windows), *example_g_r.csv* and *example_G_r.csv* are the same file.

The command line reads cif files only. A file may contain several structures (data blocks); the command line tool uses the first one, the GUI offers all of them.

************************
Graphical user interface
************************

Start the GUI with:

.. code-block::

    xPDFsim-gui

It opens in your default browser (options: ``--port``, default 8766, ``--host`` and ``--no-browser``; if the port is in use, a free one is taken). Everything runs on your computer, also without an internet connection. The window has four numbered boxes around the 3D viewer: the structures (1), the calculation (2), the PDF options (3) and the plot of the PDF (4). The small *i* icons explain every part in detail. Controls that have no effect in the current state are greyed out.

Opening structures
==================
Open one or more cif files with the *Open CIF…* button or drop them anywhere on the window, or pick one of ten classic inorganic, organic and hybrid structures from the Crystallography Open Database (COD) in the *Examples…* menu.

3D viewer
=========
Drag to turn the structure, use the mouse wheel to zoom and the right mouse button to move it; *a*, *b* and *c* look along the lattice vectors, *PNG* saves the picture. 

.. figure:: gui_viewer.png
   :width: 80 %
   :align: center

   The 3D viewer with the Cu–O bonds of HKUST-1 highlighted (left-click on the first peak of the PDF); the rest of the structure is dimmed.

Calculation (box 2)
===================
The histograms are calculated up to *r max* with the *bin width* given here, for the whole unit cell. Only these two settings need a recalculation (*Calculate PDF*); everything else is applied instantly.

*Save methods section* writes a text file for the methods section of a paper that uses the PDF on screen: a paragraph with the function, the radiation and weights, the peak widths and every other parameter and the version of xPDFsim, the references in the order cited (xPDFsim through its Zenodo DOI, https://doi.org/10.5281/zenodo.17313574, which stands for all versions; the record of every version gives its own DOI), and the equivalent command line. The compound is a placeholder, *[compound]*: replace it, and give the crystal structure and its reference yourself. Check the text and adapt it to your paper.

PDF options (box 3)
===================
The options are grouped in boxes that open and close with a click on their heading; *Convention* is open at the start.

* **Convention**: the function shown, for X-rays (upper rows: :math:`G(r)`, :math:`g(r)`, :math:`D(r)`, :math:`G_\mathrm{K}(r)`, :math:`R(r)`, :math:`\rho(r)`, :math:`T(r)`, :math:`N(r)`), neutrons or electrons (lower rows: the functions most used with them). The box below the buttons gives the definition, the unit and :math:`\langle b \rangle^2` of the structure. Switching between functions is animated and needs no recalculation.
* **Deuteration**: for the neutron functions, the percentage of D among the H atoms of the structure (default: the natural abundance, 0.015 %). Every structure keeps its own value; it is not available for structures without hydrogen.
* **Curves**: the total and the element–element partials, and the asymptotes of the function (its low-r and high-r limits, Table 4 of Peterson *et al.*). Click a name to hide or show the curve. For X-rays, pairs with hydrogen are hidden at first, as H scatters X-rays and electrons weakly; for neutrons they are shown.
* **Broadening**: the widths of the peaks: a *constant σ* (default, up to 0.4 Å) or from the *displacement parameters* of the CIF (not available for files without them); σ is also used for the atoms without displacement parameters, which a note below lists (a warning if the file has none at all; the structure box says which atoms have anisotropic or isotropic ones). *bonds* :math:`\rho_{1\text{–}3}` sharpen the peaks of atoms 1, 2 and 3 bonds apart (bonds as drawn in the viewer); :math:`\delta_1`, :math:`\delta_2` and :math:`Q_\mathrm{broad}` make the widths depend on r, with a note where they would make widths zero (see the Introduction). Also whether the broadened function or the histogram is shown; all of it is applied instantly. 
* **Reciprocal space**: the form factors :math:`f(Q)` of X-rays and electrons (default) or their constant values at :math:`Q = 0` (:math:`f = Z` for X-rays), and the termination ripples, both up to :math:`Q_\mathrm{max}` (see the Introduction). The form-factor choice is greyed out for the neutron functions, as is :math:`Q_\mathrm{max}` unless the termination ripples are on; applied instantly like everything in this box.
* **Highlighting**: the settings for highlighting distances in the viewer (see below).

Plot of the PDF (box 4)
=======================
Hover the plot to read off the values of all curves. In *zoom* mode (the default), drag across the plot to zoom into an r range; in *pan* mode, drag it to move the visible range. The mouse wheel zooms around the cursor in both modes, a double-click or *full range* shows the whole range; the fields *r* … Å next to them show the range and set it. Click a name in the legend to hide or show the curve. *CSV*, *SVG* and *PNG* export the curves shown (curves hidden in the legend or under Curves are left out); the csv file has the format of the command line tool.

.. figure:: gui_plot_neutron.png
   :width: 100 %
   :align: center

   Neutron :math:`G(r)` of HKUST-1 with its partials and asymptotes. The negative peak at 1 Å comes from the C–H bonds: H has a negative neutron scattering length.

Highlighting distances
======================
Left-click the plot to highlight the atom–atom distances that contribute most to the region around that distance (r ± the half-width set in box 3, or the histogram bins in it; shaded in orange). They are drawn as coloured rods in the viewer, while the rest of the structure is dimmed; the highlighting stays while you turn the structure. Click into the highlighted region or press Esc to remove it.

Every highlighted distance is listed in the viewer with its share of the area under the pair density :math:`R(r)` in the region. :math:`R(r)` is never negative, so the shares of all distances add up to 100 % in every convention. With neutrons, pairs with a negative product of scattering lengths (e.g. with H, Ti or Mn) contribute negatively; the shares then refer to the area under :math:`|R(r)|` and such distances are marked *negative*. All symmetry-equivalent pairs of a distance are highlighted. The colours are colour-blind safe; the stronger a distance, the brighter its colour.

Chemically nearly identical distances are grouped and highlighted together, e.g. the six Zn–N bonds of the two Zn sites of ZIF-4 (1.977–1.997 Å): a group holds the distances of one element pair that differ by at most the *group width* (default 0.03 Å) from the shortest one of the group. Symmetry-equivalent pairs always count as one distance.

The settings in box 3: the half-width of the *region*, the *group width* (0: no grouping), the *minimum share* of a highlighted group (default 10 %; at most eight groups are highlighted; if no group reaches it, as in a broad peak made of several distances that each hold a small part of it, the strongest groups are shown with a note: those with at least half the share of the strongest, at most four), the *rod thickness*, the *rod intensity* (brightness of the highlighted pairs; 1× is the plain colour, above it they glow), the number of pairs *shown per distance* (those nearest to the centre of the shown cells; far right: all) and the visibility of the *other atoms* (far left: hidden). Partials that are hidden in the plot are not highlighted.
