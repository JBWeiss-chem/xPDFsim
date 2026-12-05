"""Tests of the CIF reader, the PDF calculation and the API. Run with
``python -m unittest discover tests`` (no dependencies besides numpy)."""

import io
import itertools
import os
import unittest
from unittest import mock

import numpy as np

from xPDFsim import server, structure
from xPDFsim.cif import parse_symop, read_structures
from xPDFsim.elements import ATOMIC_NUMBERS, D_NATURAL, NEUTRON_B, hydrogen_b
from xPDFsim.main import simulate_pdf
from xPDFsim.formfactors import (LOBATO_VAN_DYCK, Q_MAX_FIT, WAASMAIER_KIRFEL, electron_form_factor,
                                  form_factor)
from xPDFsim.pdf import (SIGMA_MIN, bond_counts, bond_factor, form_factor_ratios, gen_R_r, mean_ratios, pair_msd, pair_weights,
                         partial_labels, peak_widths, q_broaden, shortest_distance, unit, width_factor,
                         zero_width_radius)
from xPDFsim.structure import Structure, cell_matrix

EXAMPLES = os.path.join(os.path.dirname(__file__), os.pardir, "xPDFsim", "static", "examples")


def example(name):
    with open(os.path.join(EXAMPLES, name), encoding="utf-8") as fh:
        return read_structures(fh.read())[0][0][1]


def simple_cif(atoms, cell="4 4 4 90 90 90", extra=""):
    a, b, c, al, be, ga = cell.split()
    rows = "\n".join(atoms)
    return f"""data_test
_cell_length_a {a}
_cell_length_b {b}
_cell_length_c {c}
_cell_angle_alpha {al}
_cell_angle_beta {be}
_cell_angle_gamma {ga}
{extra}
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_note
{rows}
"""


class TestCif(unittest.TestCase):
    def test_nacl_expansion(self):
        s = example("1000041.cif")
        self.assertEqual(len(s), 8)
        self.assertEqual(s.composition(), {"Na": 4.0, "Cl": 4.0})

    def test_quoted_values_are_not_keywords(self):
        cif = simple_cif(["Na1 Na 0 0 0 '_first'", "Cl1 Cl 0.5 0.5 0.5 'data_x'"])
        structures, _ = read_structures(cif)
        self.assertEqual(len(structures), 1)
        self.assertEqual(structures[0][1].composition(), {"Na": 1.0, "Cl": 1.0})

    def test_symop(self):
        R, t = parse_symop("-x+1/2, y-x, 2z+1/4")
        np.testing.assert_allclose(R, [[-1, 0, 0], [-1, 1, 0], [0, 0, 2]])
        np.testing.assert_allclose(t, [0.5, 0, 0.25])
        for bad in ("x,y", "x*y,y,z", "x/0,y,z", "__import__('os'),y,z"):
            with self.assertRaises(ValueError):
                parse_symop(bad)

    def test_loop_with_missing_value(self):
        cif = simple_cif(["Na1 Na 0 0 0 a", "Cl1 Cl 0.5 0.5 0.5 b", "Cl2 Cl 0.5 0.5"])
        structures, warnings = read_structures(cif)
        self.assertEqual(len(structures[0][1]), 2)
        self.assertTrue(any("not a multiple" in w for w in warnings))

    def test_invalid_cell(self):
        for cell in ((5, 5, 5, 90, 90, 0), (5, 5, 5, 120, 120, 120.1), (-1, 5, 5, 90, 90, 90)):
            with self.assertRaises(ValueError):
                cell_matrix(*cell)
        with self.assertRaises(ValueError):
            read_structures(simple_cif(["Na1 Na 0 0 0 ."], cell="4 4 4 90 90 0"))


class TestStructure(unittest.TestCase):
    def test_neighbor_list_triclinic(self):
        rng = np.random.default_rng(1)
        L = cell_matrix(3.1, 4.3, 5.2, 70, 110, 65)
        s = Structure(L, rng.random((5, 3)), [{"C": 1.0}] * 5)
        r = 7.0
        centers, neighbors, offsets, distances = s.neighbor_list(r)
        found = sorted(zip(centers, neighbors, map(tuple, offsets)))
        # brute force over a generous range of images
        expected = []
        for i, j in itertools.product(range(5), repeat=2):
            for n in itertools.product(range(-6, 7), repeat=3):
                if i == j and not any(n):
                    continue
                if np.linalg.norm(s.coords[j] + np.array(n) @ L - s.coords[i]) <= r:
                    expected.append((i, j, n))
        self.assertEqual(found, sorted(expected))

    def test_neighbor_list_cell_list(self):
        # large cells, where the sites are sorted into several bins per direction, compared with
        # all pairs over all images; also with small chunks of candidate pairs
        rng = np.random.default_rng(2)
        for cell, r in (((21, 23, 25, 90, 90, 90), 4.0), ((18, 26, 22, 75, 100, 115), 5.5),
                        ((30, 4, 30, 90, 90, 90), 6.0)):
            L = cell_matrix(*cell)
            frac = rng.random((80, 3))
            frac[0] = [1 - 1e-17, 0, 0.5]                       # rounds to the cell edge
            s = Structure(L, frac, [{"C": 1.0}] * 80)
            ranges = [range(-k, k + 1) for k in np.ceil(r * np.linalg.norm(np.linalg.inv(L), axis=0)).astype(int)]
            expected = []
            for n in itertools.product(*ranges):
                d = np.linalg.norm(s.coords[None, :, :] + np.array(n) @ L - s.coords[:, None, :], axis=2)
                for i, j in zip(*np.nonzero(d <= r)):
                    if i != j or any(n):
                        expected.append((i, j, n))
            for chunk in (structure.PAIRS_PER_CHUNK, 37):
                with mock.patch.object(structure, "PAIRS_PER_CHUNK", chunk):
                    c, nb, off, dist = s.neighbor_list(r)
                self.assertEqual(sorted(zip(c, nb, map(tuple, off))), sorted(expected))
                np.testing.assert_allclose(dist, np.linalg.norm(s.coords[nb] + off @ L - s.coords[c], axis=1))


class TestPdf(unittest.TestCase):
    def test_coordination_number(self):
        table, _, _ = simulate_pdf(example("1000041.cif"), "N_r", 10, 0.01, 0.1, True)
        self.assertAlmostEqual(table["total"][np.searchsorted(table["radii"], 3.0)], 6.0, places=6)

    def test_partials_add_up(self):
        table, _, _ = simulate_pdf(example("9015662.cif"), "G_r", 10, 0.01, 0.1, False)
        partials = sum(v for k, v in table.items() if k not in ("radii", "total"))
        np.testing.assert_allclose(partials, table["total"], atol=1e-9)

    def test_baseline_not_broadened(self):
        # below the first peak the broadened functions follow their low-r limits exactly
        s = example("1000041.cif")
        for conv, limit in (("GK_r", lambda r, rho, b2: -b2 + 0 * r),
                            ("G_r", lambda r, rho, b2: -4 * np.pi * rho * r)):
            table, rho, b2 = simulate_pdf(s, conv, 10, 0.01, 0.1, False, form_factors=False)
            low = table["radii"] < 1.5
            np.testing.assert_allclose(table["total"][low], limit(table["radii"][low], rho, b2), atol=1e-9)

    def test_broadening_near_r_max(self):
        # with a wide Gaussian, the function at r_max includes the peaks beyond it
        s = example("1000041.cif")
        for ff in (False, True):
            short, _, _ = simulate_pdf(s, "G_r", 8, 0.01, 0.4, False, form_factors=ff)
            long, _, _ = simulate_pdf(s, "G_r", 14, 0.01, 0.4, False, form_factors=ff)
            # with f(Q), weak tails of the peaks beyond the extra range of the histograms remain
            np.testing.assert_allclose(short["total"], long["total"][:len(short["total"])], atol=1e-3 if ff else 1e-6)

    def test_small_partials_keep_precision(self):
        table, _, _ = simulate_pdf(example("4002052.cif"), "rho_r", 20, 0.01, 0.1, False)
        tail = table["radii"] > 10
        self.assertGreater(table["H-H"][tail].mean(), 1e-6)


def lab6():
    """LaB6 (Pm-3m, a = 4.157 A, x(B) = 0.1993), the example of Masson & Thomas (2013)."""
    x = 0.1993
    boron = [f"{x} 0.5 0.5", f"{-x} 0.5 0.5", f"0.5 {x} 0.5", f"0.5 {-x} 0.5", f"0.5 0.5 {x}", f"0.5 0.5 {-x}"]
    atoms = ["La1 La 0 0 0 a"] + [f"B{k} B {xyz} b" for k, xyz in enumerate(boron)]
    return read_structures(simple_cif(atoms, cell="4.157 4.157 4.157 90 90 90"))[0][0][1]


class TestFormFactors(unittest.TestCase):
    def test_f0_is_z(self):
        for el in WAASMAIER_KIRFEL:
            self.assertAlmostEqual(float(form_factor(el, 0.0)), ATOMIC_NUMBERS[el], delta=0.04)
        self.assertEqual(float(form_factor("D", 5.0)), float(form_factor("H", 5.0)))
        with self.assertRaises(ValueError):
            form_factor("Es", 1.0)

    def test_masson_lab6_weights(self):
        # Table 1 of Masson & Thomas (2013), Q_max = 17 A^-1: the Faber-Ziman weights with Z
        # and their exact values a(0), the means of c_i c_j f_i f_j / <f>^2 over [0, Q_max]
        s = lab6()
        weights, _ = pair_weights(s)
        means = mean_ratios(form_factor_ratios(s), 17.0)
        for label, w_z, a_0 in (("La-La", 0.4292, 0.5824), ("B-La", 0.4518, 0.3595), ("B-B", 0.1189, 0.0584)):
            self.assertAlmostEqual(weights[label]["W"], w_z, delta=2e-4)
            self.assertAlmostEqual(weights[label]["W"] * means[label], a_0, delta=3e-3)

    def test_brute_force_fourier_transform(self):
        # q_broaden() equals the sine transform of the weighted partial structure functions
        s, sigma, q_max, dr = lab6(), 0.05, 17.0, 0.01
        table, _ = gen_R_r(s, 12, dr, verbose=False, r_extra=3.0)
        r = table["radii"]
        peaks = {"radii": r, **{label: table[label] / r for label in partial_labels(table)}}
        ratios = form_factor_ratios(s)
        fast = q_broaden(peaks, sigma, 12, q_max, True, ratios)
        q = np.linspace(0, q_max, 3001)
        wq = np.full_like(q, q[1])
        wq[[0, -1]] /= 2
        x = fast["radii"]
        slow = np.zeros_like(x)
        for label in partial_labels(table):
            s_q = np.sin(np.outer(q, r)) @ (peaks[label] * dr) * np.exp(-0.5 * (sigma * q) ** 2) * ratios[label](q)
            slow += 2 / np.pi * (s_q * wq) @ np.sin(np.outer(q, x))
        np.testing.assert_allclose(fast["total"], slow, atol=2e-3 * np.abs(slow).max())

    def test_without_form_factors_and_ripples_equals_gaussians(self):
        # h = 1 with the transform ending far beyond the Gaussian: the usual broadening
        s = example("1000041.cif")
        for conv in ("G_r", "D_r", "T_r"):
            gauss, _, _ = simulate_pdf(s, conv, 10, 0.01, 0.1, False, "neutron")
            fourier, _, _ = simulate_pdf(s, conv, 10, 0.01, 0.1, False, "neutron", termination=True, q_max=75)
            np.testing.assert_allclose(fourier["total"], gauss["total"], atol=1e-9)

    def test_form_factors_weights(self):
        # h(Q) = 1 at Q = 0, so the weights there are those with Z; the partials add up
        s = lab6()
        for h in form_factor_ratios(s).values():
            self.assertAlmostEqual(float(h(np.array([0.0]))[0]), 1.0, places=12)
        table, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.05, False, q_max=25)       # f(Q): default
        partials = sum(v for k, v in table.items() if k not in ("radii", "total"))
        np.testing.assert_allclose(partials, table["total"], atol=1e-9)
        # the heavy pair gains weight: its first peak grows compared with b = Z r_e
        z, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.05, False, form_factors=False)
        self.assertGreater(table["La-La"].max(), 1.2 * z["La-La"].max())
        # neutrons are not affected by form factors
        n, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.05, False, "neutron")
        nf, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.05, False, "neutron", form_factors=True)
        np.testing.assert_array_equal(n["total"], nf["total"])

    def test_conventions_with_form_factors(self):
        # the relations between the conventions of Peterson et al. (2021) still hold
        s = example("9015662.cif")                                      # rutile, TiO2
        out = {c: simulate_pdf(s, c, 10, 0.01, 0.1, False, form_factors=True, termination=True)
               for c in ("G_r", "g_r", "D_r", "R_r")}
        (G, rho, b2), (g, _, _), (D, _, _), (R, _, _) = out["G_r"], out["g_r"], out["D_r"], out["R_r"]
        r = G["radii"][1:]
        np.testing.assert_allclose(D["total"], b2 * G["total"], atol=1e-9)
        np.testing.assert_allclose(g["total"][1:], G["total"][1:] / (4 * np.pi * rho * r) + 1, atol=1e-9)
        np.testing.assert_allclose(R["total"][1:], r * G["total"][1:] + 4 * np.pi * rho * r**2, atol=1e-9)

    def test_q_max_range(self):
        with self.assertRaises(ValueError):
            simulate_pdf(lab6(), "G_r", 5, 0.01, 0.1, False, form_factors=True, q_max=Q_MAX_FIT + 1)

    def test_payload_has_form_factors(self):
        xray = server.pdf_payload(lab6(), 5, 0.01)["xray"]
        self.assertEqual(set(xray["f"]), {"La", "B"})
        self.assertAlmostEqual(sum(xray["f"]["La"][0]) + xray["f"]["La"][2], 57, delta=0.01)


class TestElectrons(unittest.TestCase):
    A_0 = 0.529177211       # Bohr radius in A

    def test_lobato_constraints(self):
        # Lobato & Van Dyck (2014), eq. 19: f_x(0) = 2 pi^2 a_0 sum a_i / b_i = Z for every element,
        # which also checks that no coefficient was copied wrongly
        self.assertEqual(len(LOBATO_VAN_DYCK), 103)
        for el, (a, b) in LOBATO_VAN_DYCK.items():
            z = 2 * np.pi**2 * self.A_0 * sum(ai / bi for ai, bi in zip(a, b))
            self.assertAlmostEqual(z, ATOMIC_NUMBERS[el], delta=1e-6 * ATOMIC_NUMBERS[el])
        # hydrogen: f_e(0) = a_0 (exact, eq. 10), and f_e decays as 1/Q^2 (Mott-Bethe, f_x -> 0)
        self.assertAlmostEqual(float(electron_form_factor("H", 0.0)), self.A_0, places=6)
        self.assertAlmostEqual(float(electron_form_factor("D", 1.0)), float(electron_form_factor("H", 1.0)))
        q = 5000.0                                      # f_x of Pb is negligible only far out
        mott = ATOMIC_NUMBERS["Pb"] / (8 * np.pi**2 * self.A_0 * (q / (4 * np.pi)) ** 2)
        self.assertAlmostEqual(float(electron_form_factor("Pb", q)) / mott, 1.0, delta=1e-3)

    def test_mott_bethe_agrees_at_high_q(self):
        # where f_x is accurate and Z - f_x is not small, Mott-Bethe with the X-ray fits agrees
        q = np.array([4.0, 8.0, 15.0])
        for el in ("C", "O", "Si", "Pb"):
            s2 = (q / (4 * np.pi)) ** 2
            mott = (ATOMIC_NUMBERS[el] - form_factor(el, q)) / (8 * np.pi**2 * self.A_0 * s2)
            np.testing.assert_allclose(mott, electron_form_factor(el, q), rtol=0.015)

    def test_electron_pdf(self):
        s = example("9015662.cif")                                      # rutile, TiO2
        weights, b2 = pair_weights(s, "electron")
        self.assertAlmostEqual(sum(w["W"] for w in weights.values()), 1.0)
        f_ti, f_o = float(electron_form_factor("Ti", 0)), float(electron_form_factor("O", 0))
        mean = (f_ti + 2 * f_o) / 3                                     # Å
        self.assertAlmostEqual(b2, mean**2, delta=1e-9 * b2)            # Å², not barn
        self.assertTrue(10 < b2 < 30)
        self.assertEqual(unit("D_r", "electron"), "Å² Å⁻²")
        self.assertEqual(unit("GK_r", "electron"), "Å²")
        self.assertEqual(unit("D_r", "xray"), "barn Å⁻²")
        # D(r) = <b>^2 G(r): of the order of 10, not 10^9
        d, _, _ = simulate_pdf(s, "D_r", 10, 0.01, 0.1, False, "electron")
        np.testing.assert_allclose(d["total"], b2 * simulate_pdf(s, "G_r", 10, 0.01, 0.1, False, "electron")[0]["total"], atol=1e-9)
        self.assertLess(np.abs(d["total"]).max(), 1e3)
        # f_e(0) of Ti is large (diffuse 4s shell): with f_e(Q), Ti-Ti loses weight, O-O gains
        means = mean_ratios(form_factor_ratios(s, "electron"), 25.0)
        self.assertLess(means["Ti-Ti"], 0.8)
        self.assertGreater(means["O-O"], 1.5)
        table, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.1, False, "electron")
        partials = sum(v for k, v in table.items() if k not in ("radii", "total"))
        np.testing.assert_allclose(partials, table["total"], atol=1e-9)
        const, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.1, False, "electron", form_factors=False)
        self.assertGreater(np.abs(table["Ti-Ti"] - const["Ti-Ti"]).max(), 0.1)
        # the Fourier route with constant weights equals the Gaussian broadening
        term, _, _ = simulate_pdf(s, "G_r", 10, 0.01, 0.1, False, "electron", form_factors=False,
                                  termination=True, q_max=75)
        np.testing.assert_allclose(term["total"], const["total"], atol=1e-9)

    def test_electron_payload_and_distances(self):
        s = example("1000041.cif")
        electron = server.pdf_payload(s, 5, 0.01)["electron"]
        self.assertEqual(set(electron["f"]), {"Na", "Cl"})
        t = server.distance_types(s, 5)
        f0 = {el: float(electron_form_factor(el, 0)) for el in ("Na", "Cl")}
        for k in range(len(t["d"])):
            els = [s.species[t["i"][k]], s.species[t["j"][k]]]
            w = t["n"][k] * np.prod([sum(f0[el] * o for el, o in sp.items()) for sp in els])
            self.assertAlmostEqual(t["we"][k], w, delta=1e-3 * w)


class TestDeuteration(unittest.TestCase):
    def test_hydrogen_b(self):
        self.assertAlmostEqual(hydrogen_b(D_NATURAL), NEUTRON_B["H"])
        self.assertAlmostEqual(hydrogen_b(100), NEUTRON_B["D"])
        self.assertAlmostEqual(hydrogen_b(0), -3.7406, places=3)        # 1H
        for bad in (-1, 101):
            with self.assertRaises(ValueError):
                hydrogen_b(bad)

    def test_full_deuteration_equals_d_sites(self):
        s = example("1566501.cif")                                      # urea, CH4N2O
        d = Structure(s.lattice, s.frac, [{("D" if el == "H" else el): o for el, o in sp.items()}
                                          for sp in s.species])
        w_h, b2_h = pair_weights(s, "neutron", 100)
        w_d, b2_d = pair_weights(d, "neutron")
        self.assertAlmostEqual(b2_h, b2_d)
        for label, w in w_h.items():
            self.assertAlmostEqual(w["W"], w_d[label.replace("H", "D")]["W"])
        # natural is the default, and the X-ray weights do not depend on the deuteration
        self.assertEqual(pair_weights(s, "neutron"), pair_weights(s, "neutron", D_NATURAL))
        self.assertEqual(pair_weights(s, "xray", 50), pair_weights(s, "xray"))

    def test_distance_weights_in_b_h(self):
        # the neutron weight of every type is n b_i b_j of its representative pair, for any b_H
        s = example("1566501.cif")
        t = server.distance_types(s, 6)
        for d in (0, D_NATURAL, 37, 100):
            b_h = hydrogen_b(d)
            b = [sum((b_h if el == "H" else NEUTRON_B[el]) * o for el, o in sp.items()) for sp in s.species]
            for k in range(len(t["d"])):
                w = t["wn0"][k] + t["wn1"][k] * b_h + t["wn2"][k] * b_h**2
                self.assertAlmostEqual(w, t["n"][k] * b[t["i"][k]] * b[t["j"][k]], delta=1e-4 * (1 + abs(w)))


def adp_cif(aniso, kind="U", iso=None, cell="5.1 6.3 7.2 90 104.5 90"):
    """Monoclinic P2_1/c with a Ca and an O atom; aniso: label -> (11, 22, 33, 12, 13, 23) in the
    given kind (U, B or beta); iso: label -> U_iso (or '?')."""
    a, b, c, al, be, ga = cell.split()
    iso = iso or {}
    rows = "\n".join(f"{lab} {el} {xyz} {iso.get(lab, '?')}" for lab, el, xyz in
                     (("Ca1", "Ca", "0.21 0.13 0.37"), ("O1", "O", "0.62 0.41 0.08")))
    aniso_rows = "\n".join(f"{lab} " + " ".join(f"{v:.8g}" for v in vals) for lab, vals in aniso.items())
    tags = "\n".join(f"_atom_site_aniso_{kind}_{ij}" for ij in ("11", "22", "33", "12", "13", "23"))
    return f"""data_adp
_cell_length_a {a}
_cell_length_b {b}
_cell_length_c {c}
_cell_angle_alpha {al}
_cell_angle_beta {be}
_cell_angle_gamma {ga}
_symmetry_space_group_name_H-M 'P 1 21/c 1'
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
-x,y+1/2,-z+1/2
-x,-y,-z
x,-y+1/2,z+1/2
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
{rows}
""" + (f"""loop_
_atom_site_aniso_label
{tags}
{aniso_rows}
""" if aniso else "")


class TestDisplacements(unittest.TestCase):
    U_CA = (0.012, 0.009, 0.015, 0.002, 0.004, -0.001)
    U_O = (0.020, 0.014, 0.011, -0.003, 0.002, 0.001)

    def test_aniso_formats_and_symmetry(self):
        s = read_structures(adp_cif({"Ca1": self.U_CA, "O1": self.U_O}))[0][0][1]
        self.assertEqual(len(s), 8)
        self.assertEqual(s.adp_kind, ["aniso"] * 8)
        # B = 8 pi^2 U and beta_ij = 2 pi^2 a*_i a*_j U_ij give the same tensors
        lengths = np.linalg.norm(np.linalg.inv(s.lattice), axis=0)
        idx = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
        for kind, conv in (("B", lambda u, ij: 8 * np.pi**2 * u),
                           ("beta", lambda u, ij: 2 * np.pi**2 * lengths[ij[0]] * lengths[ij[1]] * u)):
            other = {lab: tuple(conv(u, ij) for u, ij in zip(U, idx)) for lab, U in (("Ca1", self.U_CA), ("O1", self.U_O))}
            s2 = read_structures(adp_cif(other, kind=kind))[0][0][1]
            np.testing.assert_allclose(s2.adp, s.adp, rtol=1e-6, atol=1e-10)
        # U_eq = trace / 3 is invariant; the copies are rotated, so symmetry-equivalent pairs
        # (same labels, same distance) have the same mean-square displacement
        traces = np.trace(s.adp, axis1=1, axis2=2)
        np.testing.assert_allclose(traces[:4], traces[0])
        c, n, off, d = s.neighbor_list(6.0)
        m, k = pair_msd(s, c, n, off)
        self.assertTrue((k == 0).all())
        labels = np.array(s.labels)
        groups = {}
        for key, value in zip(zip(labels[c], labels[n], np.round(d, 6)), m):
            groups.setdefault(key, []).append(value)
        self.assertTrue(len(groups) < len(m) / 3)
        for values in groups.values():
            np.testing.assert_allclose(values, values[0], rtol=1e-9)
        # brute force for one pair: u.(U_i + U_j).u
        v = s.coords[n[0]] + off[0] @ s.lattice - s.coords[c[0]]
        u = v / np.linalg.norm(v)
        self.assertAlmostEqual(m[0], u @ (s.adp[c[0]] + s.adp[n[0]]) @ u)

    def test_iso_missing_and_invalid(self):
        s = read_structures(adp_cif({}, iso={"Ca1": "0.011(2)"}))[0][0][1]
        self.assertEqual(s.adp_kind.count("iso"), 4)
        self.assertEqual(s.adp_kind.count(None), 4)
        np.testing.assert_allclose(s.adp[s.has_adp], np.tile(np.eye(3) * 0.011, (4, 1, 1)), atol=1e-15)
        summary = server.adp_summary(s)
        self.assertEqual((summary["iso"], summary["none"], summary["missing"]), (4, 4, ["O1"]))
        c, n, off, _ = s.neighbor_list(5.0)
        m, k = pair_msd(s, c, n, off)
        np.testing.assert_allclose(m, 0.011 * (2 - k) * (k < 2) + 0 * k)
        # missing sites count with sigma^2 / 2: two of them give sigma
        cells = {"r": np.array([3.0]), "m": np.array([0.0]), "k": np.array([2])}
        self.assertAlmostEqual(peak_widths(cells, 0.13)[0], 0.13)
        # tensors that are not positive definite are not used (with a warning)
        structures, warnings = read_structures(adp_cif({"Ca1": (0.01, -0.002, 0.0, 0.01, 0.0, 0.004), "O1": self.U_O}))
        self.assertEqual(structures[0][1].adp_kind.count(None), 4)
        self.assertTrue(any("not positive definite" in w for w in warnings))
        # rutile (COD 9015662) gives its U_ij in the order 11 12 13 22 23 33 under the tags 11 22 33 12 13 23
        structures, warnings = read_structures(open(os.path.join(EXAMPLES, "9015662.cif")).read())
        self.assertFalse(structures[0][1].has_adp.any())

    def test_width_factor(self):
        r = np.array([0.0, 1.0, 2.0, 10.0])
        np.testing.assert_allclose(width_factor(r, delta2=1.0, qbroad=0.1), [0, 0.01, 1 - 0.25 + 0.04, 1 - 0.01 + 1])
        np.testing.assert_allclose(width_factor(r, delta1=1.5), [0, 0, 0.25, 0.85])
        cells = {"r": np.array([1.0]), "m": np.array([0.01]), "k": np.array([0])}
        self.assertAlmostEqual(peak_widths(cells, 0.1, delta1=2.0)[0], SIGMA_MIN)

    def test_zero_width_radius(self):
        self.assertEqual(zero_width_radius(), 0.0)
        self.assertAlmostEqual(zero_width_radius(delta2=1.0), 1.0)
        self.assertAlmostEqual(zero_width_radius(delta1=1.0), 1.0)
        self.assertAlmostEqual(zero_width_radius(0.5, 0.5), (0.5 + np.sqrt(2.25)) / 2)
        r0 = zero_width_radius(1.0, 1.0, 0.05)
        self.assertLess(r0, zero_width_radius(1.0, 1.0))
        self.assertAlmostEqual(float(width_factor(r0, 1.0, 1.0, 0.05)), 0.0, places=3)
        self.assertAlmostEqual(shortest_distance(example("4002052.cif")), 0.93, places=2)    # C-H of HKUST-1

    def test_narrow_peaks_keep_their_area(self):
        # delta2 = 1 makes the C-H pairs of HKUST-1 (0.93 Å) as narrow as SIGMA_MIN: on the
        # output grid, the peak keeps the area of the histogram
        s = example("4002052.cif")
        out, _, _ = simulate_pdf(s, "R_r", 3.0, 0.01, 0.1, False, form_factors=False, delta2=1.0)
        hist, _, _ = simulate_pdf(s, "R_r", 3.0, 0.01, 0.1, True)
        x, r = out["radii"], hist["radii"]
        area = out["C-H"][(x > 0.7) & (x < 1.1)].sum() * (x[1] - x[0])
        self.assertAlmostEqual(area, hist["C-H"][(r > 0.7) & (r < 1.1)].sum() * 0.01, delta=1e-3 * area)

    def test_no_ghost_combs_without_termination(self):
        # without termination, h(Q) stays constant beyond Q max: a narrow C-H peak with f(Q) is one
        # smooth peak (the periodic continuation added maxima spaced by pi/Q max = 0.126 Å)
        out, _, _ = simulate_pdf(example("4002052.cif"), "G_r", 3.0, 0.01, 0.03, False, broadening="constant")
        x = out["radii"]
        y = out["C-H"][(x > 0.5) & (x < 1.4)]
        self.assertEqual(int((np.diff(np.sign(np.diff(y))) != 0).sum()), 1)

    def test_adp_broadening_brute_force(self):
        # every pair as its own Gaussian with its exact width; differences only from the bins
        # of 0.001 Å and the grouping of the widths (2 % in sigma)
        s = example("9013321.cif")                         # quartz, anisotropic
        out, _, _ = simulate_pdf(s, "R_r", 6.0, 0.001, 0.1, False, form_factors=False, broadening="adp")
        c, n, off, d = s.neighbor_list(9.0)
        m, _ = pair_msd(s, c, n, off)
        sigma = np.sqrt(m)
        z = s.site_weights(ATOMIC_NUMBERS)
        w = z[c] * z[n] / (z.sum() / s.num_atoms()) ** 2 / s.num_atoms()
        x = out["radii"]
        ref = sum(wk * np.exp(-0.5 * ((x - dk) / sk) ** 2) / (sk * np.sqrt(2 * np.pi)) for dk, sk, wk in zip(d, sigma, w))
        self.assertLess(np.abs(out["total"] - ref).max(), 3e-3 * ref.max())
        # with r dependence
        out, _, _ = simulate_pdf(s, "R_r", 6.0, 0.001, 0.1, False, form_factors=False, broadening="adp",
                                 delta2=1.5, qbroad=0.03)
        sk_all = np.sqrt(m * width_factor(d, delta2=1.5, qbroad=0.03))
        ref = sum(wk * np.exp(-0.5 * ((x - dk) / sk) ** 2) / (sk * np.sqrt(2 * np.pi)) for dk, sk, wk in zip(d, sk_all, w))
        self.assertLess(np.abs(out["total"] - ref).max(), 3e-3 * ref.max())
        # with the correlation of the pairs up to 3 bonds apart
        corr = (0.8, 0.5, 0.2)
        out, _, _ = simulate_pdf(s, "R_r", 6.0, 0.001, 0.1, False, form_factors=False, broadening="adp",
                                 corr=corr)
        sk_all = np.sqrt(m * bond_factor(bond_counts(s, c, n, off), corr))
        ref = sum(wk * np.exp(-0.5 * ((x - dk) / sk) ** 2) / (sk * np.sqrt(2 * np.pi)) for dk, sk, wk in zip(d, sk_all, w))
        # the sharp Si-O peak (sigma 0.05 Å) stands out against the grouping of the widths (6e-4 without)
        self.assertLess(np.abs(out["total"] - ref).max(), 5e-3 * ref.max())

    def test_bond_counts(self):
        # quartz: Si-O bonds, O-Si-O and Si-O-Si angles 2 bonds, Si-O-Si-O 3 bonds
        s = example("9013321.cif")
        c, n, off, d = s.neighbor_list(4.2)
        k = bond_counts(s, c, n, off)
        el = np.array([max(sp, key=sp.get) for sp in s.species])
        si_o = (el[c] != el[n]) & (d < 1.7)
        self.assertTrue((k[si_o] == 1).all() and (k[~si_o] != 1).all())
        self.assertTrue((k[(el[c] == "O") & (el[n] == "O") & (d < 2.7)] == 2).all())
        self.assertTrue((k[(el[c] == "Si") & (el[n] == "Si") & (d < 3.2)] == 2).all())
        self.assertTrue((k[(el[c] != el[n]) & (d > 3.4) & (d < 3.6)] == 3).all())
        self.assertTrue(set(np.unique(k)) <= {0, 1, 2, 3})
        # every pair counts the same in both directions
        key = lambda i, j, o: list(zip(i, j, map(tuple, o)))
        forward = dict(zip(key(c, n, off), k))
        self.assertTrue(all(forward[(j, i, tuple(-np.array(o)))] == kk for (i, j, o), kk in forward.items()))
        # HKUST-1: C-H, C-C and Cu-O bonds; Cu-Cu of the paddle wheel is not a bond (metals)
        s = example("4002052.cif")
        c, n, off, d = s.neighbor_list(2.0)
        self.assertTrue((bond_counts(s, c, n, off) == 1).all())
        np.testing.assert_allclose(bond_factor(np.array([0, 1, 2, 3]), (0.9, 0.5)), [1, 0.1, 0.5, 1])
        with self.assertRaises(ValueError):
            simulate_pdf(s, "G_r", 5, 0.01, 0.1, False, corr=(1.0,))

    def test_constant_widths_unchanged(self):
        # the path with a width per pair gives the constant Gaussian broadening, in real and in
        # reciprocal space, and the displacement parameters change the result
        s = example("2311090.cif")                         # naphthalene, anisotropic
        for conv, kw in (("G_r", {}), ("g_r", dict(form_factors=False)), ("D_r", dict(termination=True)), ("N_r", {})):
            old, _, _ = simulate_pdf(s, conv, 8, 0.01, 0.1, False, broadening="constant", **kw)
            new, _, _ = simulate_pdf(s, conv, 8, 0.01, 0.1, False, broadening="constant", qbroad=1e-9, **kw)
            np.testing.assert_allclose(new["total"], old["total"], atol=1e-6 * np.abs(old["total"]).max() + 2e-2 * (conv == "N_r"))
            adp, _, _ = simulate_pdf(s, conv, 8, 0.01, 0.1, False, broadening="adp", **kw)
            # (N(r) is cumulative: only the steps are smoothed differently)
            self.assertGreater(np.abs(adp["total"] - old["total"]).max(), 0.05 * np.abs(old["total"]).max() if conv != "N_r" else 0.5)
            if conv != "N_r":
                partials = sum(v for k, v in adp.items() if k not in ("radii", "total"))
                np.testing.assert_allclose(partials, adp["total"], atol=1e-9)
        # without displacement parameters, "adp" is the constant width
        nacl = example("1000041.cif")
        a, _, _ = simulate_pdf(nacl, "G_r", 8, 0.01, 0.1, False, broadening="adp")
        b, _, _ = simulate_pdf(nacl, "G_r", 8, 0.01, 0.1, False)                 # the default
        np.testing.assert_array_equal(a["total"], b["total"])

    def test_cells_payload_and_distances(self):
        s = example("2311090.cif")
        p = server.pdf_payload(s, 6, 0.01)
        for label, y in p["partials"].items():
            c = p["cells"][label]
            hist = np.bincount(c["b"], weights=c["w"], minlength=len(y))
            np.testing.assert_allclose(hist, y, rtol=1e-5, atol=1e-6 * max(y))
            self.assertTrue(set(c["nb"]) <= {0, 1, 2, 3})
        self.assertTrue(p["adp"])
        nacl = server.pdf_payload(example("1000041.cif"), 6, 0.01)
        self.assertFalse(nacl["adp"])
        self.assertTrue(all(m == 0 for c in nacl["cells"].values() for m in c["m"]))
        self.assertEqual(server.adp_summary(s)["aniso"], 36)
        dist = server.distance_types(s, 4.0)
        self.assertTrue(all(k == 0 for k in dist["k"]))
        self.assertTrue(all(0.005 < m < 0.2 for m in dist["m"]))
        self.assertEqual(dist["nb"][int(np.argmin(dist["d"]))], 1)        # the shortest distance is a bond
        # the histograms reach further for broad peaks
        self.assertGreater(server.reach(example("2107954.cif"), 20), server.R_EXTRA)


class TestServer(unittest.TestCase):
    def setUp(self):
        with open(os.path.join(EXAMPLES, "1000041.cif"), encoding="utf-8") as fh:
            self.text = fh.read()

    def test_load(self):
        out = server.api_load({"text": self.text, "r_max": 10, "dr": 0.01})
        self.assertEqual(out["structures"][0]["structure"]["formula"], "NaCl")

    def request(self, path, method="GET", **headers):
        environ = {"REQUEST_METHOD": method, "PATH_INFO": path, "HTTP_HOST": "127.0.0.1:8766",
                   "CONTENT_LENGTH": "2", "wsgi.input": io.BytesIO(b"{}")}
        environ.update({f"HTTP_{k.upper()}": v for k, v in headers.items()})
        status = []
        server.app(environ, lambda s, h: status.append(s))
        return status[0]

    def test_host_and_origin(self):
        with mock.patch.object(server, "ALLOWED_HOSTS", set(server.LOOPBACK)):
            self.assertTrue(self.request("/api/startup").startswith("200"))
            self.assertTrue(self.request("/api/startup", host="localhost:8766").startswith("200"))
            self.assertTrue(self.request("/api/startup", host="evil.example:8766").startswith("403"))
            self.assertTrue(self.request("/api/pdf", "POST", origin="http://127.0.0.1:8766").startswith("400"))
            self.assertTrue(self.request("/api/pdf", "POST", origin="https://evil.example").startswith("403"))

    def test_bad_block(self):
        for block in (5, "x", None):
            with self.assertRaises(server.ClientError):
                server.api_pdf({"text": self.text, "block": block})


class TestStaticBuild(unittest.TestCase):
    def test_call(self):
        # the static build calls the API in-process, without HTTP
        import json
        with open(os.path.join(EXAMPLES, "1000041.cif"), encoding="utf-8") as fh:
            text = fh.read()
        status, reply = server.call("/api/load", json.dumps({"text": text, "r_max": 10, "dr": 0.01}))
        self.assertEqual(status, 200)
        loaded = json.loads(reply)
        self.assertEqual(loaded["structures"][0]["structure"]["formula"], "NaCl")
        # the version and the citation of xPDFsim, for the methods section of the GUI
        from xPDFsim.version import CITATION, version
        self.assertEqual(loaded["version"], version())
        self.assertNotEqual(version(), "unknown")
        self.assertEqual(loaded["citation"]["doi"], CITATION["doi"])
        status, reply = server.call("/api/pdf", json.dumps({"text": text, "block": 7}))
        self.assertEqual(status, 400)
        self.assertIn("error", json.loads(reply))
        self.assertEqual(server.call("/api/nope")[0], 404)

    def test_build(self):
        import tempfile
        import zipfile
        from xPDFsim.static_site import build
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "site")
            files = build(out, "https://example.org/pyodide")
            self.assertLessEqual({"index.html", "app.js", "local.js", "worker.js", ".nojekyll",
                                  os.path.join("examples", "catalog.json")}, set(files))
            zname = next(f for f in files if f.startswith("xPDFsim-") and f.endswith(".zip"))
            with open(os.path.join(out, "index.html"), encoding="utf-8") as fh:
                html = fh.read()
            self.assertIn('data-mode="static" data-pyodide="https://example.org/pyodide/" '
                          f'data-package="{zname}"', html)
            names = zipfile.ZipFile(os.path.join(out, zname)).namelist()
            self.assertIn("xPDFsim/server.py", names)
            self.assertIn("xPDFsim/formfactors.py", names)
            # Pyodide has no metadata of the package: the version is written into the zip
            from xPDFsim.version import version
            info = zipfile.ZipFile(os.path.join(out, zname)).read("xPDFsim/_build_info.py").decode()
            self.assertEqual(info, f"VERSION = {version()!r}\n")
            self.assertIn(f'data-version="{version()}"', html)        # shown in the header
            self.assertFalse(any("static" in n.split("/")[1:-1] for n in names))
            self.assertEqual(build(out, "https://example.org/pyodide"), files)  # same content, same name
            other = os.path.join(d, "other")
            os.mkdir(other)
            with self.assertRaises(ValueError):      # a folder that is not a build is not replaced
                build(other)


if __name__ == "__main__":
    unittest.main()
