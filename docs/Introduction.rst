############
Introduction
############

***********************************
Various pair distribution functions
***********************************
There is a plethora of different pair distribution functions and various definitions. In this code, the definitions, names and units of Peterson *et al.* :sup:`1` are used, including the corrections of Peterson and Keen. :sup:`2` These build on the relations established by Keen. :sup:`3` xPDFsim calculates X-ray, neutron and electron PDFs. For neutrons, :math:`b_i` is the coherent scattering length of element :math:`i` (in fm) (*Neutron Data Booklet*, 2nd ed., 2003, with Sears' values). For X-rays, it is :math:`b_i = r_\mathrm{e} f_i(Q)`, with the classical electron radius :math:`r_\mathrm{e}` = 2.818 fm and the atomic form factor :math:`f_i(Q)`, whose :math:`Q` dependence is taken into account exactly (see *X-ray form factors* below); alternatively, the constant :math:`f_i = Z_i`, i.e. the X-ray scattering length at :math:`Q = 0`, :math:`b_i = Z_i r_\mathrm{e}`, with the atomic number :math:`Z_i`, can be chosen. For electrons, it is the electron form factor :math:`b_i = f_{\mathrm{e},i}(Q)` (in Å), likewise with its :math:`Q` dependence or its value at :math:`Q = 0` (see *Electron PDFs* below). The radiation is chosen with the option ``--radiation`` (``xray``, ``neutron`` or ``electron``) or in the PDF options of the graphical user interface. Some elements, e.g. H, Ti and Mn, have negative neutron scattering lengths, so neutron partials can be negative.

All functions are calculated from the weighted radial distribution function (eq. 15 of Peterson *et al.*):

.. math::
  R(r) = \frac{1}{N} \sum_{\mu\nu} \frac{b_\mu b_\nu}{\langle b \rangle^2}\ \delta(r - r_{\mu\nu}),
  \qquad \langle b \rangle = \sum_i c_i b_i

where the sum runs over all pairs of atoms :math:`\mu \neq \nu` at the distance :math:`r_{\mu\nu}`, :math:`N` is the number of atoms in the unit cell and :math:`c_i` is the atomic fraction of element :math:`i`. In practice, the distances are sorted into histograms of width :math:`\mathrm{d}r` (option ``-b``), which are then broadened with Gaussians whose widths follow from the displacement parameters of the atoms (see *Peak widths* below).

.. figure:: NaCl_R_r.png
   :width: 100 %
   :align: center

   X-ray :math:`R(r)` of NaCl (COD 1000041) with its element–element partials and the asymptote :math:`4\pi\rho_0 r^2` (dashed), as shown by the graphical user interface.

:math:`R(r)` is very intuitive, but it grows as :math:`4\pi\rho_0 r^2` (with the average number density :math:`\rho_0`), which makes it impractical for plotting. The other functions follow from it (Table 5 and Appendix A of Peterson *et al.*):

.. list-table::
   :header-rows: 1

   * - Option ``-p``
     - Function
     - Definition
     - Low-r limit
     - High-r limit
     - Unit
   * - ``G_r``
     - reduced pair distribution function
     - :math:`G(r) = 4\pi r [\rho(r) - \rho_0]`
     - :math:`-4\pi\rho_0 r`
     - :math:`0`
     - Å\ :sup:`-2`
   * - ``g_r``
     - pair distribution function
     - :math:`g(r) = \rho(r) / \rho_0`
     - :math:`0`
     - :math:`1`
     - –
   * - ``D_r``
     - differential correlation function
     - :math:`D(r) = \langle b \rangle^2 G(r)`
     - :math:`-4\pi\rho_0 \langle b \rangle^2 r`
     - :math:`0`
     - barn Å\ :sup:`-2`
   * - ``GK_r``
     - total radial distribution function
     - :math:`G_\mathrm{K}(r) = \langle b \rangle^2 [g(r) - 1]`
     - :math:`-\langle b \rangle^2`
     - :math:`0`
     - barn
   * - ``R_r``
     - weighted radial distribution function
     - :math:`R(r)`
     - :math:`0`
     - :math:`4\pi\rho_0 r^2`
     - Å\ :sup:`-1`
   * - ``rho_r``
     - density function
     - :math:`\rho(r) = R(r) / 4\pi r^2`
     - :math:`0`
     - :math:`\rho_0`
     - Å\ :sup:`-3`
   * - ``T_r``
     - total correlation function
     - :math:`T(r) = \langle b \rangle^2 R(r) / r`
     - :math:`0`
     - :math:`4\pi\rho_0 \langle b \rangle^2 r`
     - barn Å\ :sup:`-2`
   * - ``N_r``
     - coordination number
     - :math:`N(r) = \int_0^r \mathrm{RDF}(r')\,\mathrm{d}r'`
     - :math:`0`
     - :math:`\tfrac{4}{3}\pi\rho_0 r^3`
     - –

The limits and units are those of Table 4 of Peterson *et al.*, which also lists *atom* (e.g. atom Å\ :sup:`-2` for :math:`G(r)`); like radians, it is omitted here. :math:`\langle b \rangle^2` is given in barn (1 barn = 100 fm\ :sup:`2` = :math:`10^{-8}` Å\ :sup:`2`) for X-rays and neutrons. For electrons, it is given in Å\ :sup:`2`, which then takes the place of barn: :math:`G_\mathrm{K}(r)` is in Å\ :sup:`2`, :math:`D(r)` and :math:`T(r)` in Å\ :sup:`2` Å\ :sup:`-2` (see *Electron PDFs*). Units such as barn Å\ :sup:`-2` and Å\ :sup:`2` Å\ :sup:`-2` are formally dimensionless; they are written out to show that the function carries the factor :math:`\langle b \rangle^2`.

.. figure:: NaCl_g_r.png
   :width: 100 %
   :align: center

   X-ray :math:`g(r)` of NaCl with its partials; it tends to 1 (dashed) at high :math:`r`.

Following Peterson *et al.*, :math:`g(r)` and :math:`G(r)` are the recommended functions: :math:`g(r)` is bounded by 0 and 1 and emphasises low-r features, while the oscillations of :math:`G(r)` have the same weight at all distances. :math:`g(r)` is the default function of the command line tool; the graphical user interface starts with :math:`G(r)`.

.. figure:: NaCl_G_r-2.png
   :width: 100 %
   :align: center

   X-ray :math:`G(r)` of NaCl with its partials and the asymptotes :math:`-4\pi\rho_0 r` below the first peak and 0 (dashed).

Partial functions
=================
Every function except :math:`N(r)` is written out with its element-element partials. They are given as the contributions of the element pairs to the total, i.e. the partial functions multiplied by the Faber-Ziman weights (Appendix F of Peterson *et al.*)

.. math::
  W_{ij} = c_i c_j \frac{b_i b_j}{\langle b \rangle^2}, \qquad \sum_{i,j} W_{ij} = 1,

so that the partials add up to the total, for example :math:`G(r) = \sum_{i,j} W_{ij} G_{ij}(r)` (eq. 66). The weights of the two orders of an unlike pair (e.g. Na-Cl and Cl-Na) are combined into one partial.

Peak widths
===========
Every pair of atoms gives a Gaussian peak; its width describes the thermal (and static) displacements of the two atoms, which the histograms of the ideal structure do not contain. xPDFsim offers the following models (``--broadening``, ``--delta1``, ``--delta2``, ``--qbroad``; *Broadening* in the GUI):

* **Constant width** (``--broadening constant``, the default): every pair has the width :math:`\sigma` (``-s``). It is the simplest and most robust model and needs nothing from the CIF.
* **Displacement parameters** (``--broadening adp``). The width of the pair of atoms :math:`i` and :math:`j` is their mean-square displacement along the pair, from the displacement parameters of the CIF, as for uncorrelated motion: :sup:`7, 8`

  .. math::
    \sigma_{ij}'^2 = \mathbf{u}^\mathrm{T} (\mathbf{U}_i + \mathbf{U}_j)\, \mathbf{u},

  with the unit vector :math:`\mathbf{u}` from :math:`i` to :math:`j` and the Cartesian displacement tensors :math:`\mathbf{U}`. Anisotropic parameters are read as :math:`U^{ij}`, :math:`B^{ij} = 8\pi^2 U^{ij}` or :math:`\beta^{ij} = 2\pi^2 a^*_i a^*_j U^{ij}`, and converted with :math:`\mathbf{U} = \mathbf{A} \mathbf{N} \mathbf{U}^{ij} \mathbf{N} \mathbf{A}^\mathrm{T}` (lattice vectors :math:`\mathbf{A}` as columns, :math:`\mathbf{N} = \mathrm{diag}(a^*, b^*, c^*)`); :sup:`10, 11` the tensors of the atoms generated by symmetry are rotated with the symmetry operation, so symmetry-equivalent pairs have the same width. Otherwise :math:`U_\mathrm{iso}` (or :math:`B_\mathrm{iso}/8\pi^2`) is used, i.e. :math:`\mathbf{U} = U_\mathrm{iso} \mathbf{1}`. Pairs along the long axes of the ellipsoids and pairs of light or loosely bound atoms (e.g. H, solvent, organic linkers) get broader peaks than with a constant width. Atoms without displacement parameters count with :math:`U_\mathrm{iso} = \sigma^2/2` (``-s``), so a pair of two of them has the width :math:`\sigma`; the command line tool and the GUI say which atoms these are, and without any displacement parameters every pair has the width :math:`\sigma`. Tensors that are not positive definite are not used (with a warning): the CIF of rutile among the examples (COD 9015662) gives its :math:`U^{ij}` in the order 11, 12, 13, 22, 23, 33 under the tags 11, 22, 33, 12, 13, 23.
* **Correlated motion of bonded atoms** (``--bond-corr``, *bonds* :math:`\rho_{1\text{–}3}` in the GUI). The displacement parameters describe the motion of single atoms; bonded atoms, and atoms of rigid groups, move largely together, so the distance between them varies much less than the sum of their displacements suggests. With the correlation coefficient :math:`\rho` of the displacements of the two atoms along the pair, :math:`\sigma_{ij}^2 = \sigma_i^2 + \sigma_j^2 - 2\rho\,\sigma_i\sigma_j`, :sup:`8` which xPDFsim applies as

  .. math::
    \sigma_{ij}^2 = \sigma_{ij}'^2 \, (1 - \rho_n),

  with separate coefficients :math:`\rho_1`, :math:`\rho_2` and :math:`\rho_3` for the atoms 1, 2 and 3 bonds apart (bonds, angles and torsions): :math:`n` is the number of bonds on the shortest path between them through the periodic network of bonds, the bonds being those drawn in the viewer (closer than the sum of the covalent radii + 0.45 Å; no metal–metal bonds in structures with nonmetals). Pairs further apart are not correlated. This sharpens the peaks of bonded atoms where they are, independent of r: in HKUST-1 (COD 4002052), ``--bond-corr 0.92 0.83 0.75`` gives the bonded C–C and C–O pairs :math:`\sigma` ≈ 0.07 Å instead of 0.24 Å (the Cu–Cu pair of the paddle wheel, 2.6 Å, is four bonds apart and stays broad). Suitable values depend on the rigidity of the groups and are best refined against a measurement; for rigid organic groups about 0.9, 0.8 and 0.7. It also acts on the constant width, and :math:`\delta_{1,2}` and :math:`Q_\mathrm{broad}` act on top.
* **r dependence**: the motion of neighbouring atoms is correlated, which makes the near peaks sharper than the displacement parameters (which describe the motion of single atoms) suggest; the noise and resolution at high :math:`Q` broaden the far peaks. Both are described as in PDFgui and diffpy.srreal: :sup:`7–9`

  .. math::
    \sigma_{ij}^2 = \sigma_{ij}'^2 \left(1 - \frac{\delta_1}{r} - \frac{\delta_2}{r^2} + Q_\mathrm{broad}^2 r^2\right),

  with :math:`\delta_2` (Å\ :sup:`2`) for low and :math:`\delta_1` (Å) for high temperatures (use one of them) and :math:`Q_\mathrm{broad}` (Å\ :sup:`-1`). All three default to 0; they also act on the constant width. The terms in :math:`1/r` are a series expansion, meaningful only where they are small against 1. Where the factor reaches 0 (below :math:`r = (\delta_1 + \sqrt{\delta_1^2 + 4\delta_2})/2` without :math:`Q_\mathrm{broad}`), the peaks get the smallest width, 0.02 Å (the grid of the broadened functions, on which narrower Gaussians would lose their area), and the command line tool and the GUI warn if there are pairs that close. This limits the model for frameworks and molecular crystals with large displacement parameters: in HKUST-1 at 273 K (COD 4002052, :math:`U_\mathrm{eq}` = 0.025–0.04 Å\ :sup:`2`), the bonded C–C and C–O pairs get :math:`\sigma'` ≈ 0.24 Å, while bonded pairs in measured PDFs are typically much sharper (σ of the order of 0.05–0.1 Å), i.e. their motion is correlated by 80–95 %. Sharpening them that much needs :math:`\delta_2` ≈ 2 Å\ :sup:`2`, which already makes the factor negative at the C–H (0.93 Å) and C–O (1.25 Å) distances: the correlation follows the bonds, not the distance alone.

All of this works with the form factors and the termination ripples: the peaks are broadened in real space with their own widths first, and the :math:`Q` dependence of the weights and the cut at :math:`Q_\mathrm{max}` act on them in reciprocal space (convolutions commute, so for a constant width this is the same as before). For speed, the pairs are grouped by distance (the bins, ``-b``) and by mean-square displacement (steps of 4 %, i.e. 2 % in :math:`\sigma`); compared with a sum over all pairs with their exact widths, the grouping of the widths changes the peaks by about 0.2 % of their height (up to 0.4 % for peaks sharpened by the bond correlation). Not modelled: correlations that depend on more than the number of bonds (e.g. librations of whole molecules, which correlate distant atoms of a molecule more than nearby atoms of neighbouring molecules); the damping of the peaks by the resolution of the instrument (:math:`Q_\mathrm{damp}`, an envelope :math:`\exp[-(Q_\mathrm{damp} r)^2/2]` of the amplitudes rather than a width); and correlated motion from lattice dynamics or molecular dynamics.

X-ray form factors
==================
X-rays are scattered by the electrons, so the scattering length of an atom is :math:`r_\mathrm{e} f_i(Q)` with the atomic form factor :math:`f_i(Q)`, which is :math:`Z_i` at :math:`Q = 0` and decreases with :math:`Q`, faster for light atoms than for heavy ones. The X-ray weights of the pairs therefore depend on :math:`Q`, :sup:`4`

.. math::
  \gamma_{ij}(Q) = c_i c_j \frac{f_i(Q) f_j(Q)}{\langle f(Q) \rangle^2},

and a measured X-ray PDF is not a weighted sum of the partials with constant weights. The usual approximation, :math:`W_{ij} = \gamma_{ij}(0)` with :math:`f_i = Z_i`, can be far off for structures with heavy and light atoms: for LaB\ :sub:`6` with :math:`Q_\mathrm{max} = 17` Å\ :sup:`-1`, the effective weight of the La–La pairs is 0.58 instead of 0.43, that of the B–B pairs 0.058 instead of 0.119. :sup:`4`

By default (``--form-factors Q``, *form factors f(Q)* in the GUI), xPDFsim includes the :math:`Q` dependence of the form factors exactly, with the method derived by Masson and Thomas: :sup:`4` every partial :math:`G_{ij}(r)` is convolved with the Fourier transform of :math:`\gamma_{ij}(Q)` up to :math:`Q_\mathrm{max}` (eqs. 10 and 11 of the paper). In practice, the peaks of the partials are Fourier transformed (FFT), multiplied with :math:`h_{ij}(Q) \exp(-\sigma^2 Q^2/2)`, where :math:`h_{ij}(Q) = \gamma_{ij}(Q)/\gamma_{ij}(0)`, and transformed back. The X-ray form factors themselves are the five-Gaussian fits of Waasmaier and Kirfel, :sup:`5` valid up to :math:`\sin\theta/\lambda = 6` Å\ :sup:`-1` (:math:`Q_\mathrm{max} \le 75.4` Å\ :sup:`-1`), for the neutral atoms H to Cf. The effect: pairs of heavy atoms gain weight, pairs of light atoms lose it, and the peaks of pairs with light atoms get broader wings (the Fourier transform of :math:`h_{ij}(Q)`). The partials still add up to the total, and the asymptotes are unchanged. :math:`D(r)`, :math:`G_\mathrm{K}(r)` and :math:`T(r)` keep :math:`\langle b \rangle^2` at :math:`Q = 0`, so that :math:`D(r) = \langle b \rangle^2 G(r)` etc. still hold. With ``--form-factors constant`` (*constant f(0)* in the GUI), the usual approximation :math:`f_i = Z_i` is used at all :math:`Q`, i.e. the constant weights :math:`W_{ij}`; elements without tabulated form factors (beyond Cf) need it. Neutron scattering lengths do not depend on :math:`Q`, so the choice has no effect on the neutron functions.

With ``--termination`` (*termination ripples* in the GUI), the Fourier transform ends at :math:`Q_\mathrm{max}` (eq. 15 of the paper): the peaks get the oscillating wings of measured PDFs. This also works for neutrons. Without it, :math:`h_{ij}(Q)` stays at its value at :math:`Q_\mathrm{max}` beyond (so :math:`Q_\mathrm{max}` sets up to where the :math:`Q` dependence is included, and :math:`Q_\mathrm{max} \to 0` gives the constant :math:`f(0)`). Masson and Thomas's series of shifted "ghosts" (eq. 15a), the periodic continuation of :math:`h_{ij}(Q)`, holds for partials terminated at :math:`Q_\mathrm{max}`; applied to the unterminated peaks, it adds combs of ghosts spaced by :math:`\pi/Q_\mathrm{max}` that narrow peaks do not smooth out (3 % of the highest peak of HKUST-1 at :math:`\sigma` = 0.06 Å and :math:`Q_\mathrm{max}` = 25 Å\ :sup:`-1`). Both options act on the broadened functions except :math:`N(r)`; the histograms keep the weights at :math:`Q = 0`. The default :math:`Q_\mathrm{max}` (``--qmax``) is 25 Å\ :sup:`-1`, typical of synchrotron measurements.

Electron PDFs
=============
Electrons are scattered by the electrostatic potential of the atoms, i.e. by the nucleus and the electrons. In the kinematical (single-scattering) approximation, the electron PDF is defined like the X-ray PDF, with the electron form factor :math:`f_\mathrm{e}(Q)` (in Å) instead of :math:`r_\mathrm{e} f(Q)`. It is related to the X-ray form factor by the Mott–Bethe formula,

.. math::
  f_\mathrm{e}(s) = \frac{Z - f(s)}{8 \pi^2 a_0 s^2}, \qquad s = \frac{\sin\theta}{\lambda} = \frac{Q}{4\pi},

with the Bohr radius :math:`a_0`. All methods of the X-ray functions apply unchanged: the Faber–Ziman weights :math:`\gamma_{ij}(Q) = c_i c_j f_{\mathrm{e},i} f_{\mathrm{e},j} / \langle f_\mathrm{e} \rangle^2`, the exact treatment of their :math:`Q` dependence with the method of Masson and Thomas :sup:`4` (derived for X-rays, but it only requires weights that depend on :math:`Q`), and the termination ripples. What does not carry over is the parametrisation of the form factors:

* The Mott–Bethe formula applied to the X-ray fits of Waasmaier and Kirfel :sup:`5` diverges at low :math:`Q`: the fits give :math:`f(0)` = :math:`Z` only to 0.04, and :math:`Z - f(s)` is divided by :math:`s^2` (e.g. +167 % for C and +197 % for Na at :math:`Q = 0.05` Å\ :sup:`-1`). With :math:`f(0)` of the fit instead of :math:`Z`, it stays finite but is up to 5 % too low below :math:`Q = 1` Å\ :sup:`-1` (Na, Pb), as the Gaussian fits do not fix the curvature of :math:`f(s)` at :math:`s = 0`, which determines :math:`f_\mathrm{e}(0) \propto Z \langle r^2 \rangle`. Above :math:`Q \approx 4` Å\ :sup:`-1`, it agrees with the fits below within about 1 %.
* xPDFsim therefore uses the fits of Lobato and Van Dyck :sup:`6` to the electron form factors of Kirkland (for :math:`g = Q/2\pi` up to 12 Å\ :sup:`-1`, the same :math:`Q` range as the X-ray fits), which are built from the electron form factor of the hydrogen atom and fulfil the physical constraints exactly: the measured :math:`f_\mathrm{e}(0)`, :math:`f(0) = Z` and the asymptote :math:`Z/(8\pi^2 a_0 s^2)`. They cover H to Lr.

Units: :math:`f_\mathrm{e}` is of the order of 1 Å (e.g. 2.03 Å for O and 8.78 Å for Ti at :math:`Q = 0`), about :math:`10^5` times the X-ray and neutron scattering lengths of a few fm. In barn, :math:`\langle b \rangle^2` would thus be of the order of :math:`10^9` (rutile: :math:`1.8 \cdot 10^9` barn), and so would :math:`D(r)`, :math:`G_\mathrm{K}(r)` and :math:`T(r)`. For electrons, :math:`\langle b \rangle^2` is therefore given in Å\ :sup:`2` (1 Å\ :sup:`2` = :math:`10^8` barn; rutile: 18.3 Å\ :sup:`2`), and these functions in Å\ :sup:`2` Å\ :sup:`-2` and Å\ :sup:`2` instead of barn Å\ :sup:`-2` and barn. The functions without :math:`\langle b \rangle^2`, such as :math:`G(r)` and :math:`g(r)`, are the same in both units.

The constant weights (``--form-factors constant``) use :math:`f_\mathrm{e}(0)`. They are a much poorer approximation than :math:`f = Z` for X-rays: :math:`f_\mathrm{e}` falls off much faster with :math:`Q`, and :math:`f_\mathrm{e}(0) \propto Z \langle r^2 \rangle` is large for atoms with diffuse outer shells. For rutile (TiO\ :sub:`2`), the Ti–Ti weight is 0.47 with :math:`f_\mathrm{e}(0)` but 0.32 on average up to :math:`Q_\mathrm{max} = 25` Å\ :sup:`-1`, and the O–O weight 0.10 instead of 0.19, i.e. the opposite of the X-ray correction.

Limitations: the form factors are those of neutral atoms; for ions, :math:`f_\mathrm{e}` differs strongly at low :math:`Q` (it diverges as :math:`1/Q^2` for a net charge). Dynamical (multiple) scattering and inelastic scattering, which affect measured electron PDFs, are not modelled. The values are non-relativistic: at an acceleration voltage with the Lorentz factor :math:`\gamma`, :math:`f_\mathrm{e}` is :math:`\gamma` times larger (:math:`\gamma^2 = 1.94` at 200 kV). This cancels in the normalised functions such as :math:`G(r)` and :math:`g(r)`, but :math:`\langle b \rangle^2` and the functions in Å\ :sup:`2` (:math:`D(r)`, :math:`G_\mathrm{K}(r)`, :math:`T(r)`) scale with :math:`\gamma^2`.

*******
Sources
*******
1. Peterson, P. F., Olds, D., McDonnell, M. T. & Page, K. Illustrated formalisms for total scattering data: a guide for new practitioners. *J. Appl. Cryst.* **54**, 317–332 (2021).
2. Peterson, P. F. & Keen, D. A. Illustrated formalisms for total scattering data: a guide for new practitioners. Corrigendum and addendum. *J. Appl. Cryst.* **54**, 1542–1545 (2021).
3. Keen, D. A. A comparison of various commonly used correlation functions for describing total scattering. *J. Appl. Cryst.* **34**, 172–177 (2001).
4. Masson, O. & Thomas, P. Exact and explicit expression of the atomic pair distribution function as obtained from X-ray total scattering experiments. *J. Appl. Cryst.* **46**, 461–465 (2013).
5. Waasmaier, D. & Kirfel, A. New analytical scattering-factor functions for free atoms and ions. *Acta Cryst.* **A51**, 416–431 (1995).
6. Lobato, I. & Van Dyck, D. An accurate parameterization for scattering factors, electron densities and electrostatic potentials for neutral atoms that obey all physical constraints. *Acta Cryst.* **A70**, 636–649 (2014).
7. Jeong, I.-K., Proffen, Th., Mohiuddin-Jacobs, F. & Billinge, S. J. L. Measuring correlated atomic motion using X-ray diffraction. *J. Phys. Chem. A* **103**, 921–924 (1999).
8. Jeong, I.-K., Heffner, R. H., Graf, M. J. & Billinge, S. J. L. Lattice dynamics and correlated atomic motion from the atomic pair distribution function. *Phys. Rev. B* **67**, 104301 (2003).
9. Farrow, C. L., Juhás, P., Liu, J. W., Bryndin, D., Božin, E. S., Bloch, J., Proffen, Th. & Billinge, S. J. L. PDFfit2 and PDFgui: computer programs for studying nanostructure in crystals. *J. Phys.: Condens. Matter* **19**, 335219 (2007).
10. Trueblood, K. N., Bürgi, H.-B., Burzlaff, H., Dunitz, J. D., Gramaccioli, C. M., Schulz, H. H., Shmueli, U. & Abrahams, S. C. Atomic displacement parameter nomenclature. *Acta Cryst.* **A52**, 770–781 (1996).
11. Grosse-Kunstleve, R. W. & Adams, P. D. On the handling of atomic anisotropic displacement parameters. *J. Appl. Cryst.* **35**, 477–480 (2002).
