"""X-ray, neutron and electron pair distribution functions.

The definitions follow P. F. Peterson, D. Olds, M. T. McDonnell & K. Page,
J. Appl. Cryst. 54, 317-332 (2021) and the corrigendum by P. F. Peterson &
D. A. Keen, J. Appl. Cryst. 54, 1542-1545 (2021). For neutrons, b_i is the
coherent scattering length of the element (Neutron Data Booklet, Sears'
values). For X-rays, it is b_i = r_e f_i(Q), with the atomic form factors of
Waasmaier & Kirfel (see formfactors.py), or optionally the scattering length at
Q = 0, b_i = Z_i r_e. The Q dependence of the form factors is taken into account
exactly with the method of O. Masson & P. Thomas, J. Appl. Cryst. 46, 461-465
(2013): every partial is convolved with the Fourier
transform of the Q dependence of its weight (see q_broaden()). For electrons,
b_i = f_e,i(Q), the electron form factor of Lobato & Van Dyck (kinematical
scattering, neutral atoms; see formfactors.py), likewise with its Q dependence or its value at Q = 0.

The functions are passed around as tables: dictionaries of numpy arrays with
the key "radii", one key per element pair (the partials) and "total".
"""

import itertools
import numpy as np

from .elements import ATOMIC_NUMBERS, D_NATURAL, NEUTRON_B, hydrogen_b
from .formfactors import Q_MAX_FIT, electron_form_factor, form_factor

R_E = 2.8179403262      # classical electron radius in fm
FM2_PER_BARN = 100.0
RADIATIONS = ("xray", "neutron", "electron")
FM_PER_ANGSTROM = 1e5
# <b>^2 of electrons in A^2 (1 A^2 = 1e8 barn), as f_e is about 1 A; in barn, D, G_K and T
# of electrons would be of the order of 1e9
FM2_PER_B2_UNIT = {"xray": FM2_PER_BARN, "neutron": FM2_PER_BARN, "electron": FM_PER_ANGSTROM**2}
# radiations whose scattering lengths depend on Q: their form factors
FORM_FACTORS = {"xray": form_factor, "electron": electron_form_factor}

# Real-space functions of Table 4 of Peterson et al. (2021) with their units,
# the most commonly used first
CONVENTIONS = {
    "G_r": "Å⁻²",                # reduced pair distribution function, eq. (19)
    "g_r": "",                   # pair distribution function, eq. (22)
    "D_r": "barn Å⁻²",           # differential correlation function, eq. (28)
    "GK_r": "barn",              # total radial distribution function, eq. (26)
    "R_r": "Å⁻¹",                # weighted radial distribution function, eq. (15)
    "rho_r": "Å⁻³",              # density function, eq. (16)
    "T_r": "barn Å⁻²",           # total correlation function, eq. (29)
    "N_r": "",                   # coordination number, eq. (31)
}
OUT_STEP = 0.02         # Angstrom, grid of the broadened functions
MSD_RATIO = 1.04        # the mean-square displacements of the pairs are grouped in steps of 4 % (2 % in sigma)
BONDS_MAX = 3           # correlated motion of the pairs up to 3 bonds apart (bond_counts())
SIGMA_MIN = OUT_STEP    # Angstrom, smallest peak width (where the correlated-motion terms reach 0): narrower
                        # Gaussians are not resolved on the output grid (their samples lose their area)
PAIRS_PER_CHUNK = 2_000_000


def pair_msd(structure, centers, neighbors, offsets):
    """Mean-square displacement of every pair along its direction, from the displacement
    parameters of both sites: msd = u.U_i.u + u.U_j.u with the unit vector u from i to j,
    as for uncorrelated motion (e.g. Jeong et al., Phys. Rev. B 67, 104301 (2003)).

    Returns:
        numpy array: The part from the sites with displacement parameters (Å^2).
        numpy array: The number of sites of the pair without them (0, 1 or 2).
    """
    L = structure.lattice
    cart = structure.coords
    # the six components of U per site, NaN without displacement parameters
    U6 = structure.adp[:, [0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]]
    known = np.zeros(len(centers))
    missing = np.zeros(len(centers), dtype=np.int64)
    for lo in range(0, len(centers), PAIRS_PER_CHUNK):
        i, j = centers[lo:lo + PAIRS_PER_CHUNK], neighbors[lo:lo + PAIRS_PER_CHUNK]
        v = cart[j] + offsets[lo:lo + PAIRS_PER_CHUNK] @ L - cart[i]
        u = v / np.linalg.norm(v, axis=1)[:, np.newaxis]
        uu = np.column_stack([u[:, 0]**2, u[:, 1]**2, u[:, 2]**2,
                              2 * u[:, 0] * u[:, 1], 2 * u[:, 0] * u[:, 2], 2 * u[:, 1] * u[:, 2]])
        p_i, p_j = (U6[i] * uu).sum(axis=1), (U6[j] * uu).sum(axis=1)
        known[lo:lo + len(i)] = np.nan_to_num(p_i) + np.nan_to_num(p_j)
        missing[lo:lo + len(i)] = np.isnan(p_i).astype(np.int64) + np.isnan(p_j)
    return known, missing


def bond_counts(structure, centers, neighbors, offsets, n_max=BONDS_MAX):
    """Number of bonds (Structure.bonds()) on the shortest path between the two sites of every
    pair: 1 for bonded pairs, 2 for the 1,3 pairs (e.g. across a bond angle), up to n_max;
    0 for pairs further apart in the bond network, not connected, and a site with itself.

    The paths are followed through the periodic bond network (site, cell offset) from every
    site, n_max bonds deep; then every pair (i, j + offset) is looked up.
    """
    n_sites = len(structure)
    counts = np.zeros(len(centers), dtype=np.int64)
    b_i, b_j, b_off = structure.bonds()
    if not len(b_i):
        return counts
    order = np.argsort(b_i, kind="stable")
    b_i, b_j, b_off = b_i[order], b_j[order], b_off[order]
    start = np.searchsorted(b_i, np.arange(n_sites + 1))
    degree = np.diff(start)
    # a path of up to n_max bonds changes the cell by at most n_max times the largest offset of a bond
    reach = n_max * max(int(np.abs(b_off).max()), 1)
    side = 2 * reach + 1

    def key(i, j, off):
        cell = ((off[:, 0] + reach) * side + off[:, 1] + reach) * side + off[:, 2] + reach
        return (i.astype(np.int64) * n_sites + j) * side**3 + cell

    # breadth first: the paths of n bonds end at (site, offset) not reached with fewer bonds
    s, t, off = np.arange(n_sites), np.arange(n_sites), np.zeros((n_sites, 3), dtype=np.int64)
    seen = np.sort(key(s, t, off))                  # every site with itself: 0 bonds
    found_keys, found_n = [], []
    for n in range(1, n_max + 1):
        steps = degree[t]
        edge = np.repeat(start[t], steps) + np.arange(steps.sum()) - np.repeat(np.cumsum(steps) - steps, steps)
        s, t, off = np.repeat(s, steps), b_j[edge], np.repeat(off, steps, axis=0) + b_off[edge]
        k, first = np.unique(key(s, t, off), return_index=True)
        new = ~np.isin(k, seen, assume_unique=True)
        k, first = k[new], first[new]
        s, t, off = s[first], t[first], off[first]
        found_keys.append(k)
        found_n.append(np.full(len(k), n))
        seen = np.union1d(seen, k)
        if not len(k):
            break
    keys, ns = np.concatenate(found_keys), np.concatenate(found_n)
    order = np.argsort(keys)
    keys, ns = keys[order], ns[order]
    # look up the pairs, in chunks; offsets beyond the reach of the paths are not connected
    for lo in range(0, len(centers), PAIRS_PER_CHUNK):
        o = offsets[lo:lo + PAIRS_PER_CHUNK]
        near = (np.abs(o) <= reach).all(axis=1)
        k = key(centers[lo:lo + PAIRS_PER_CHUNK], neighbors[lo:lo + PAIRS_PER_CHUNK], np.clip(o, -reach, reach))
        at = np.minimum(np.searchsorted(keys, k), len(keys) - 1)
        hit = near & (keys[at] == k)
        counts[lo:lo + len(k)] = np.where(hit, ns[at], 0)
    return counts


def width_factor(r, delta1=0.0, delta2=0.0, qbroad=0.0):
    """Factor of the mean-square displacement of a pair at the distance r: sigma^2 = msd *
    (1 - delta1/r - delta2/r^2 + qbroad^2 r^2), the correlated motion of near neighbours
    (delta1 at high, delta2 at low temperature) and the broadening by the noise at high Q,
    as in PDFgui and diffpy.srreal (JeongPeakWidth; Jeong et al., Phys. Rev. B 67, 104301
    (2003)). Where it reaches 0, the peaks get the width SIGMA_MIN."""
    r = np.asarray(r, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = 1 - delta1 / r - delta2 / r**2 + (qbroad * r) ** 2
    return np.where(r > 0, np.maximum(corr, 0.0), 0.0)


def zero_width_radius(delta1=0.0, delta2=0.0, qbroad=0.0):
    """The distance below which width_factor() is 0 (0 if it is positive everywhere): the
    pairs closer than that get the width SIGMA_MIN. The terms -delta1/r - delta2/r^2 are a
    series in 1/r, so they are only meaningful where they stay well below 1."""
    if not (delta1 or delta2):
        return 0.0
    hi = (delta1 + np.sqrt(delta1**2 + 4 * delta2)) / 2      # the root without qbroad
    if not qbroad:
        return float(hi)
    # qbroad only raises the factor, so the root lies below hi
    r = np.linspace(1e-6, hi, 20001)
    below = r[width_factor(r, delta1, delta2, qbroad) <= 0]
    return float(below.max()) if len(below) else 0.0


def shortest_distance(structure, r=4.0):
    """The shortest distance between two sites (up to r; None beyond)."""
    d = structure.neighbor_list(r)[3]
    d = d[d > 1e-6]
    return float(d.min()) if len(d) else None


def bond_factor(n, corr=None):
    """Factor 1 - rho_n of the mean-square displacement of the pairs n bonds apart
    (bond_counts()), with the correlation coefficients corr = (rho_1, rho_2, rho_3) of their
    motion: sigma^2 = sigma_i^2 + sigma_j^2 - 2 rho sigma_i sigma_j with sigma_i = sigma_j.
    1 for n = 0 (further apart) or without corr."""
    if not corr or not any(corr):
        return np.ones(np.shape(n))
    rho = np.zeros(BONDS_MAX + 1)
    rho[1:len(corr) + 1] = corr
    return 1 - rho[np.asarray(n)]


def peak_widths(cells, sigma, delta1=0.0, delta2=0.0, qbroad=0.0, corr=None):
    """Standard deviation of the peak of every cell of gen_R_r(cells=True): the sites without
    displacement parameters count with U_iso = sigma^2 / 2 (so that a pair of two such
    sites has the width sigma); the correlation of the pairs up to 3 bonds apart
    (bond_factor()) and the r dependence (width_factor()) multiply the mean-square displacement."""
    msd = (cells["m"] + cells["k"] * sigma**2 / 2) * bond_factor(cells.get("n", 0), corr)
    return np.sqrt(np.maximum(msd * width_factor(cells["r"], delta1, delta2, qbroad), SIGMA_MIN**2))


def gen_R_r(structure, r_max, dr, verbose=True, radiation="xray", r_extra=1.0, deuteration=D_NATURAL,
            cells=False, adp=True, bonds=False):
    """Takes a Structure, calculates neighbor lists, transforms them
    into a histogram, and finally transforms them into the weighted radial
    distribution function R(r) [Peterson et al. (2021), eq. (15)].

    Args:
        structure (Structure): Structure of which the PDF shall be calculated.
        r_max (float or int): Maximum r to which the PDF shall be calculated.
        dr (float or int): Bin width of the histogram.
        verbose (Boolean): If True, progress messages are printed.
        radiation (string): "xray", "neutron" or "electron", sets the scattering lengths.
        r_extra (float): The histograms go on to r_max + r_extra, so that
        broadening near r_max includes the peaks beyond it (about 6 sigma).
        deuteration (float): Percentage of D among the H atoms (neutrons).
        cells (Boolean): If True, the histograms are also returned split up by the
        mean-square displacement of the pairs (see below).

    Returns:
        dictionary: Table of the R(r) histograms. The partials are the
        weighted contributions of the element pairs, which add up to the total.
        float: Number density of the material.
        dictionary: Only with cells=True: per element pair the non-empty cells of a
        histogram over the distance and the mean-square displacement of the pairs
        (pair_msd()), as arrays "r" (bin centre), "m" (msd from the displacement
        parameters, grouped in steps of MSD_RATIO), "k" (sites without them), "n" (bonds
        between the sites, with bonds=True; else 0) and "w" (contribution to R(r), as the
        histograms).
        adp (Boolean): If False, the displacement parameters are ignored (every
        pair counts as two sites without them, i.e. with the constant width).
        bonds (Boolean): If True, the cells are also split by the number of bonds between the
        two sites (bond_counts(), "n": 1 to BONDS_MAX, 0 beyond), for bond_factor().
    """
    # composition with partial occupancies counted fractionally
    elements = list(structure.composition())
    total_atoms = structure.num_atoms()
    rho = total_atoms / structure.volume
    weights, _ = pair_weights(structure, radiation, deuteration)

    # Histogram bins; calculated up to r_max + r_extra so that broadening near
    # r_max is not truncated
    n_bins = int(round((r_max + r_extra) / dr))
    radii = (np.arange(n_bins) + 0.5) * dr

    if verbose:
        if structure.is_ordered:
            print("Ordered structure detected.\n")
        else:
            print("Disordered structure detected.\n")
        print("Calculating PDF...\n")

    occupancies = get_occupancies(structure, elements)
    centers, neighbors, offsets, distances = structure.neighbor_list(r_max + r_extra)

    # Histogram distances of every element pair, weighted by the occupancies
    # of both sites (1 for ordered structures); the bins are uniform, so the
    # bin of every distance is computed once and counted with bincount
    bins = np.floor(distances / dr).astype(np.int64)
    inside = bins < n_bins
    bins, centers, neighbors, offsets = bins[inside], centers[inside], neighbors[inside], offsets[inside]
    if cells:
        # cells: (bin, msd step, sites without displacement parameters) as one integer key
        if adp:
            known, missing = pair_msd(structure, centers, neighbors, offsets)
        else:
            known, missing = np.zeros(len(bins)), np.full(len(bins), 2, dtype=np.int64)
        with np.errstate(divide="ignore"):
            step = np.where(known > 0, np.rint(np.log(known) / np.log(MSD_RATIO)), -10**4).astype(np.int64)
        n_bonds = bond_counts(structure, centers, neighbors, offsets) if bonds else np.zeros(len(bins), dtype=np.int64)
        n_types = BONDS_MAX + 1
        keys, cell_of = np.unique(((bins * 2**15 + (step + 2**14)) * 3 + missing) * n_types + n_bonds,
                                  return_inverse=True)
        cell_of = cell_of.ravel()
        keys, cell_n = np.divmod(keys, n_types)
        cell_bin, rest = np.divmod(keys, 2**15 * 3)
        cell_step, cell_missing = np.divmod(rest, 3)
        cell_step -= 2**14
        cell_m = np.where(cell_step > -10**4, MSD_RATIO ** cell_step.astype(float), 0.0)
        cell_table = {}
    table = {"radii": radii}
    for i, j in itertools.combinations_with_replacement(range(len(elements)), 2):
        occupancy_weights = occupancies[centers, i] * occupancies[neighbors, j]
        if i != j:
            occupancy_weights += occupancies[centers, j] * occupancies[neighbors, i]
        hist = np.bincount(bins, weights=occupancy_weights, minlength=n_bins)

        label = pair_label(elements[i], elements[j])
        table[label] = weights[label]["bb"] / (total_atoms * dr) * hist
        if cells:
            w = np.bincount(cell_of, weights=occupancy_weights, minlength=len(keys))
            used = w != 0
            cell_table[label] = {"r": radii[cell_bin[used]], "m": cell_m[used], "k": cell_missing[used],
                                 "n": cell_n[used], "w": weights[label]["bb"] / (total_atoms * dr) * w[used]}

    table["total"] = sum(table[label] for label in partial_labels(table))
    if cells:
        return table, rho, cell_table
    return table, rho


def max_width(structure, sigma, r_max, delta1=0.0, delta2=0.0, qbroad=0.0):
    """Upper bound of the peak widths up to r_max (+ their reach): two sites with the largest
    displacement along any direction (or sigma^2 / 2 without displacement parameters)."""
    u_max = sigma**2 / 2
    if structure is not None and structure.has_adp.any():
        u_max = max(u_max, float(np.linalg.eigvalsh(structure.adp[structure.has_adp]).max()))
    r = r_max + 6 * np.sqrt(2 * u_max) * (1 + qbroad * r_max) + 1
    factor = max(1.0, 1 - delta1 / r - delta2 / r**2 + (qbroad * r) ** 2)
    return float(np.sqrt(2 * u_max * factor))


def width_broaden(cells, x, sigma, delta1=0.0, delta2=0.0, qbroad=0.0, factor=None, odd=False, dr=None, corr=None):
    """Sum of Gaussians, one per cell of gen_R_r(cells=True), with the width of its
    pairs (peak_widths()), on the uniform grid x.

    Args:
        cells (dictionary): Label -> cells of an element pair.
        x (numpy array): Uniform grid, starting at 0.
        sigma (float): Width of the pairs of sites without displacement parameters.
        delta1, delta2, qbroad (float): See width_factor().
        corr (tuple): Correlation of the pairs 1, 2 and 3 bonds apart (bond_factor()).
        factor (function): Optional, multiplies the area of a cell at r (e.g. a(r) of
        linear_terms() for the peaks of a convention).
        odd (Boolean): If True, every peak at r is accompanied by a negative one at -r
        (G(r)-like functions extended to r < 0, see q_broaden()).
        dr (float): Bin width of the histograms (the cells hold R(r) per bin).

    Returns:
        dictionary: Label -> broadened partial, and their sum ("total").
    """
    step = x[1] - x[0]
    out = {"radii": x}
    for label, c in cells.items():
        r, w = c["r"], c["w"] * dr
        if factor is not None:
            w = w * factor(r)
        s = peak_widths(c, sigma, delta1, delta2, qbroad, corr)
        if odd:
            near = r < 6 * s
            r, w, s = np.r_[r, -r[near]], np.r_[w, -w[near]], np.r_[s, s[near]]
        # every Gaussian on the grid points within 6 sigma of its centre
        lo = np.maximum(np.ceil((r - 6 * s) / step), 0).astype(np.int64)
        hi = np.minimum(np.floor((r + 6 * s) / step), len(x) - 1).astype(np.int64)
        n = np.maximum(hi - lo + 1, 0)
        y = np.zeros(len(x))
        ends = np.cumsum(n)
        cuts = np.searchsorted(ends, np.arange(PAIRS_PER_CHUNK, ends[-1] if len(ends) else 0, PAIRS_PER_CHUNK))
        for a, b in zip(np.r_[0, cuts], np.r_[cuts, len(r)]):
            nk = n[a:b]
            if not nk.sum():
                continue
            first = np.cumsum(nk) - nk
            idx = np.repeat(lo[a:b], nk) + np.arange(nk.sum()) - np.repeat(first, nk)
            sk, rk = np.repeat(s[a:b], nk), np.repeat(r[a:b], nk)
            amp = np.repeat(w[a:b] / (s[a:b] * np.sqrt(2 * np.pi)), nk)
            y += np.bincount(idx, weights=amp * np.exp(-0.5 * ((x[idx] - rk) / sk) ** 2), minlength=len(x))
        out[label] = y
    out["total"] = sum(out[label] for label in cells)
    return out


def partial_labels(table):
    """The element pairs of a table."""
    return [label for label in table if label not in ("radii", "total")]


def unit(convention, radiation="xray"):
    """Unit of a function: that of CONVENTIONS, with A^2 instead of barn for electrons."""
    if radiation == "electron":
        return CONVENTIONS[convention].replace("barn", "Å²")
    return CONVENTIONS[convention]


def pair_label(element_1, element_2):
    """Label of an element pair, e.g. 'Cl-Na'."""
    return "-".join(sorted([element_1, element_2]))


def scattering_length(element, radiation, deuteration=D_NATURAL):
    """Scattering length b of an element in fm.

    Args:
        element (string): Element symbol.
        radiation (string): "xray" (b = Z r_e), "neutron" (coherent
        scattering length) or "electron" (b = f_e(0), the electron form factor
        at Q = 0, non-relativistic).
        deuteration (float): Percentage of D among the H atoms, which sets the
        neutron scattering length of H (sites given as D are always D).

    Returns:
        float: Scattering length in fm.
    """
    if radiation == "xray":
        return ATOMIC_NUMBERS[element] * R_E
    if radiation == "electron":
        return float(electron_form_factor(element, 0.0)) * FM_PER_ANGSTROM
    if radiation == "neutron":
        if element == "H":
            return hydrogen_b(deuteration)
        try:
            return NEUTRON_B[element]
        except KeyError:
            raise ValueError(f"No neutron scattering length is tabulated for {element}.")
    raise ValueError(f"Unknown radiation {radiation}")


def pair_weights(structure, radiation="xray", deuteration=D_NATURAL):
    """Weights of all element pairs for X-rays, neutrons or electrons (at Q = 0).

    Args:
        structure (Structure): Structure of which the PDF shall be calculated.
        radiation (string): "xray", "neutron" or "electron".
        deuteration (float): Percentage of D among the H atoms (neutrons).

    Returns:
        dictionary: For every pair label, "bb" = b_i b_j / <b_coh>^2 (the factor
        in eq. 15) and "W" = the Faber-Ziman weight c_i c_j b_i b_j / <b_coh>^2
        of eq. (61), summed over both orders of unlike pairs, so that the
        weights of all pairs add up to 1. With neutrons, elements with a
        negative scattering length (e.g. H, Ti, Mn) give negative weights.
        float: <b_coh>^2 in barn (eq. 57), for electrons in A^2 (see unit()).

    Raises:
        ValueError: If a scattering length is missing or <b_coh> is zero.
    """
    composition = structure.composition()
    total = sum(composition.values())
    fraction = {el: amount / total for el, amount in composition.items()}
    elements = list(composition)
    b = {el: scattering_length(el, radiation, deuteration) for el in elements}
    mean_b = sum(fraction[el] * b[el] for el in elements)
    if abs(mean_b) < 1e-6:
        raise ValueError("The average scattering length is zero, so the normalised functions are not defined.")
    weights = {}
    for el_1, el_2 in itertools.combinations_with_replacement(elements, 2):
        bb = b[el_1] * b[el_2] / mean_b**2
        c_1, c_2 = fraction[el_1], fraction[el_2]
        multiplicity = 1 if el_1 == el_2 else 2
        weights[pair_label(el_1, el_2)] = {"bb": bb, "W": multiplicity * c_1 * c_2 * bb}
    mean_b2 = mean_b**2 / FM2_PER_B2_UNIT[radiation]
    return weights, mean_b2


def linear_terms(convention, r, rho, mean_b2):
    """Every function X(r) of Table 4 except N(r) is linear in R(r):
    X(r) = a(r) R(r) + c(r) W, with W = 1 for the total and the Faber-Ziman
    weight for the partials (Appendix A1 and F of Peterson et al., 2021).

    Returns:
        numpy array: a(r).
        numpy array: c(r).
    """
    zero = np.zeros_like(r)
    if convention == "R_r":
        return np.ones_like(r), zero
    if convention == "rho_r":
        return 1 / (4 * np.pi * r**2), zero
    if convention == "g_r":
        return 1 / (4 * np.pi * rho * r**2), zero
    if convention == "GK_r":
        return mean_b2 / (4 * np.pi * rho * r**2), zero - mean_b2
    if convention == "G_r":
        return 1 / r, -4 * np.pi * rho * r
    if convention == "D_r":
        return mean_b2 / r, -4 * np.pi * rho * mean_b2 * r
    if convention == "T_r":
        return mean_b2 / r, zero
    raise ValueError(f"Unknown convention {convention}")


def convert_R_r(table, rho, convention, weights, mean_b2):
    """Converts R(r) histograms into another real-space function.

    Args:
        table (dictionary): Table generated by gen_R_r().
        rho (float): Number density of the material.
        convention (string): One of CONVENTIONS.
        weights (dictionary): Pair weights generated by pair_weights().
        mean_b2 (float): <b_coh>^2 generated by pair_weights() (barn; electrons: A^2).

    Returns:
        dictionary: Table of the converted functions. N(r) is given as total
        only, as it is not weighted by the scattering lengths.
    """
    radii = table["radii"]
    labels = partial_labels(table)
    out = {"radii": radii}

    if convention == "N_r":
        # Unweighted RDF(r) of eq. (14), integrated up to the bin centres
        dr = radii[1] - radii[0]
        rdf = sum(table[label] / weights[label]["bb"] for label in labels)
        out["total"] = (np.cumsum(rdf) - rdf / 2) * dr
        return out

    a, c = linear_terms(convention, radii, rho, mean_b2)
    for label in labels:
        out[label] = a * table[label] + c * weights[label]["W"]
    out["total"] = a * table["total"] + c
    return out


def baselines(convention, r, rho, weights, mean_b2, labels):
    """The terms c(r) W of linear_terms() on the grid r, for every label of a table.

    They are smooth (constant or linear in r), so broadening must leave them
    unchanged; broadening them with the histograms would bend them where the
    Gaussians are cut off, at r = 0 and at the end of the histograms.

    Returns:
        dictionary: Label -> c(r) W (zero for N(r)).
    """
    if convention == "N_r":
        return {label: np.zeros_like(r) for label in labels}
    with np.errstate(divide="ignore"):         # a(r) is infinite at r = 0, c(r) is not
        _, c = linear_terms(convention, r, rho, mean_b2)
    return {label: c *(1.0 if label == "total" else weights[label]["W"]) for label in labels}


def write_csv(table, filename):
    """Writes a table as a CSV file: radii, partials, total."""
    labels = ["radii"] + [label for label in table if label != "radii"]
    data = np.column_stack([table[label] for label in labels])
    np.savetxt(filename, data, delimiter=",", header=",".join(labels), comments="", fmt="%.10g")


def asymptotes(convention, r, rho, mean_b2):
    """Low-r and high-r limits of Table 4 of Peterson et al. (2021).

    Returns:
        list: The limits as arrays over r.
    """
    zero = np.zeros_like(r)
    return {
        "R_r": [zero, 4 * np.pi * rho * r**2],
        "rho_r": [zero, zero + rho],
        "g_r": [zero, zero + 1],
        "GK_r": [zero - mean_b2, zero],
        "G_r": [-4 * np.pi * rho * r, zero],
        "D_r": [-4 * np.pi * rho * mean_b2 * r, zero],
        "T_r": [zero, 4 * np.pi * rho * mean_b2 * r],
        "N_r": [zero, 4 / 3 * np.pi * rho * r**3],
    }[convention]


def get_occupancies(structure, elements):
    """Builds a matrix containing the occupancy of every element on every site.

    Args:
        structure (Structure): Structure of which the PDF shall be calculated.
        elements (list): Element symbols present in the structure.

    Returns:
        numpy array: Occupancies with shape (number of sites, number of
        elements).
    """
    element_index = {el: k for k, el in enumerate(elements)}
    occupancies = np.zeros((len(structure), len(elements)))
    for site_index, species in enumerate(structure.species):
        for el, occupancy in species.items():
            occupancies[site_index, element_index[el]] += occupancy
    return occupancies


def form_factor_ratios(structure, radiation="xray"):
    """Q dependence of the X-ray or electron weights of the element pairs, relative to Q = 0.

    The Faber-Ziman weight of a pair is c_i c_j f_i(Q) f_j(Q) / <f(Q)>^2 (eq. 4 of
    Masson & Thomas, 2013); at Q = 0 it is W of pair_weights(). The ratio
    h(Q) = [f_i f_j / <f>^2] / [f_i(0) f_j(0) / <f(0)>^2] is 1 at Q = 0, where
    f(0) = Z within the accuracy of the fits. The functions with
    <b>^2 (D, G_K, T) keep their definitions with the constant <b>^2 at Q = 0 (<Z r_e>^2, <f_e(0)>^2),
    e.g. D(r) = <b>^2 G(r), so the same ratios apply to them. For electrons, f is
    the electron form factor f_e(Q) and f_e(0) is its exact value at Q = 0.

    Args:
        structure (Structure): Structure of which the PDF shall be calculated.
        radiation (string): "xray" or "electron".

    Returns:
        dictionary: Pair label -> function of a numpy array of Q (A^-1).

    Raises:
        ValueError: If no form factor is tabulated for an element.
    """
    composition = structure.composition()
    total = sum(composition.values())
    fraction = {el: amount / total for el, amount in composition.items()}
    # f(0) instead of Z (the fits deviate from Z by up to 0.04), so that h(0) = 1 exactly
    form_factor = FORM_FACTORS[radiation]
    f_0 = {el: float(form_factor(el, 0.0)) for el in fraction}    # raises if not tabulated
    mean_z = sum(c * f_0[el] for el, c in fraction.items())

    def ratio(el_1, el_2):
        zz = f_0[el_1] * f_0[el_2]
        def h(q):
            ff = form_factor(el_1, q) * form_factor(el_2, q) / zz
            mean_f = sum(c * form_factor(el, q) for el, c in fraction.items())
            return ff * (mean_z / mean_f) ** 2
        return h

    return {pair_label(el_1, el_2): ratio(el_1, el_2)
            for el_1, el_2 in itertools.combinations_with_replacement(list(fraction), 2)}


def mean_ratios(ratios, q_max, n=4001):
    """Means of the ratios of form_factor_ratios() over [0, Q_max]: a_ij(0) of Masson &
    Thomas (2013, eq. 19) divided by W, the effective factor of each pair weight."""
    q = np.linspace(0, q_max, n)
    trapezoid = lambda y: (y.sum() - (y[0] + y[-1]) / 2) * (q[1] - q[0])
    return {label: float(trapezoid(h(q)) / q_max) for label, h in ratios.items()}


def q_broaden(table, sigma, r_max, q_max, termination=True, ratios=None):
    """Broadens the peaks of G(r)-like functions in reciprocal space.

    Every partial is extended to r < 0 as an odd function (as G(r) is) and
    multiplied in reciprocal space with

        H(Q) = h(Q) exp(-sigma^2 Q^2 / 2)    for Q <= Q_max, 0 beyond,

    where h(Q) is the Q dependence of its weight (form_factor_ratios(); 1 if
    ratios is None). This is the exact expression of Masson & Thomas (2013,
    eqs. 10 and 11), including the termination ripples of the Fourier transform
    at Q_max. With termination=False, h(Q) stays at h(Q_max) beyond Q_max: the Q dependence
    is included up to Q_max, without termination ripples. (Continuing h(Q) periodically,
    their eq. 15a, is exact only for partials terminated at Q_max; on the unterminated
    peaks, it adds combs of 'ghosts' spaced by pi/Q_max, which narrow peaks do not smooth
    out.) With h = 1 and
    termination=False, this is plain Gaussian broadening.

    Args:
        table (dictionary): Peaks of the partials on the histogram grid (bin
        centres (k + 1/2) dr), e.g. R(r)/r; a "total" entry is ignored.
        sigma (float): Standard deviation of the Gaussian broadening in A.
        r_max (float): End of the output grid.
        q_max (float): Maximum Q of the Fourier transform in A^-1.
        termination (Boolean): If True, the transform ends at Q_max.
        ratios (dictionary): Optional, label -> h(Q) (form_factor_ratios()).

    Returns:
        dictionary: The broadened partials and their sum ("total") on a grid of
        OUT_STEP from 0 to r_max.
    """
    radii = table["radii"]
    dr = radii[1] - radii[0]
    tau = dr / 2                                # bin centres are odd multiples of tau
    idx = np.rint(radii / tau).astype(np.int64)
    # periodic grid; 4 times the histograms, so that the wrapped-around tails stay small
    size = 1 << int(np.ceil(np.log2(4 * (idx[-1] + 1))))
    q = 2 * np.pi * np.arange(size // 2 + 1) / (size * tau)
    window = q <= q_max if termination else np.ones(len(q), dtype=bool)
    # h(Q) only on [0, Q_max]: cut off there, or constant beyond
    folded = np.minimum(q, q_max)
    base = np.exp(-0.5 * (sigma * q) ** 2) * window / tau

    x = np.linspace(0, r_max, int(round(r_max / OUT_STEP)) + 1)
    out = {"radii": x}
    for label in partial_labels(table):
        delta = np.zeros(size)
        delta[idx] = table[label] * dr
        delta[size - idx] = -table[label] * dr
        spectrum = base if ratios is None else base * ratios[label](folded)
        smooth = np.fft.irfft(np.fft.rfft(delta) * spectrum, n=size)
        out[label] = np.interp(x / tau, np.arange(size), smooth)
    out["total"] = sum(out[label] for label in partial_labels(table))
    return out


def q_broaden_widths(cells, dr, sigma, r_max, q_max, termination=True, ratios=None,
                     delta1=0.0, delta2=0.0, qbroad=0.0, corr=None):
    """q_broaden() with a width for every pair (cells of gen_R_r(cells=True)): the
    peaks of G(r) (R(r)/r) are broadened in real space with their own widths
    (width_broaden(), extended to r < 0 as an odd function) and then multiplied in
    reciprocal space with h(Q) up to Q_max, cut off there or constant beyond.
    As convolutions commute, this equals q_broaden() where all widths are the same.

    Returns:
        dictionary: The broadened partials and their sum ("total") on a grid of
        OUT_STEP from 0 to r_max.
    """
    tau = dr / 2
    reach = max((c["r"].max() + 6 * peak_widths(c, sigma, delta1, delta2, qbroad, corr).max()
                 for c in cells.values() if len(c["r"])), default=r_max)
    n = int(np.ceil(reach / tau)) + 1
    size = 1 << int(np.ceil(np.log2(4 * n)))
    grid = np.arange(n) * tau
    peaks = width_broaden(cells, grid, sigma, delta1, delta2, qbroad, factor=lambda r: 1 / r, odd=True, dr=dr,
                          corr=corr)
    q = 2 * np.pi * np.arange(size // 2 + 1) / (size * tau)
    window = q <= q_max if termination else np.ones(len(q), dtype=bool)
    folded = np.minimum(q, q_max)
    x = np.linspace(0, r_max, int(round(r_max / OUT_STEP)) + 1)
    out = {"radii": x}
    for label in cells:
        f = np.zeros(size)
        f[:n] = peaks[label]
        f[size - np.arange(1, n)] = -peaks[label][1:]
        spectrum = window if ratios is None else window * ratios[label](folded)
        smooth = np.fft.irfft(np.fft.rfft(f) * spectrum, n=size)
        out[label] = np.interp(x / tau, np.arange(size), smooth)
    out["total"] = sum(out[label] for label in cells)
    return out


def peak_factor(convention, r, rho, mean_b2):
    """m(r) = a(r) r of linear_terms(): converts the peaks of G(r)-like functions
    (R(r)/r) into the peaks of the convention, X(r) - c(r) W = m(r) [R(r)/r]. Not finite
    at r = 0 for most conventions (see convert_peaks())."""
    with np.errstate(divide="ignore", invalid="ignore"):
        a, _ = linear_terms(convention, r, rho, mean_b2)
        return a * r


def convert_peaks(table, convention, rho, mean_b2):
    """Applies peak_factor() to a table of broadened G(r)-like peaks. The peaks are
    odd in r, so they vanish as r at r = 0: there, the functions with a(r) ~ 1/r^2
    (g(r), rho(r), G_K(r)) have a finite limit, taken from the next grid point, and
    the others are 0."""
    r = table["radii"]
    m = peak_factor(convention, r, rho, mean_b2)
    out = {"radii": r}
    for label in table:
        if label == "radii":
            continue
        y = m * table[label]
        if not np.isfinite(y[0]):
            # the peaks vanish as r, so a(r) r [R(r)/r] -> 0 unless a(r) ~ 1/r^2
            y[0] = m[1] * table[label][1] if convention in ("rho_r", "g_r", "GK_r") else 0.0
        out[label] = y
    return out
