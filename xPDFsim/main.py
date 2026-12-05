import os
import argparse
import sys
import numpy as np
from .cif import read_structures
from .pdf import (CONVENTIONS, FORM_FACTORS, OUT_STEP, Q_MAX_FIT, RADIATIONS, baselines, convert_R_r,
                  convert_peaks, form_factor_ratios, gen_R_r, linear_terms, max_width, pair_weights, partial_labels, BONDS_MAX,
                  q_broaden, q_broaden_widths, shortest_distance, unit, width_broaden, write_csv,
                  zero_width_radius, SIGMA_MIN)
from .elements import D_NATURAL
from .version import version
from .utils import broaden_pdfs


Q_MAX_DEFAULT = 25.0     # A^-1, typical of synchrotron PDF measurements
R_EXTRA_Q = 3.0          # A, histograms beyond r_max for the termination ripples and the form factors


def broaden_or_truncate(table, sigma, r_max, histogram, baseline=None):
    """Applies Gaussian broadening, or only cuts the raw histogram at r_max.

    Args:
        table (dictionary): Histograms with a "radii" entry (see pdf.py).
        sigma (float): Standard deviation for Gaussian broadening.
        r_max (float or int): Maximum r to which the PDF was calculated
        histogram (Boolean): If True, no gaussian broadening is applied.
        baseline (function): Optional, takes a grid r and returns the smooth
        part of every function (label -> array), which is not broadened.

    Returns:
        dictionary: Broadened or truncated data.
    """
    if histogram:
        inside = table["radii"] <= r_max
        return {label: values[inside] for label, values in table.items()}
    if baseline is None:
        return broaden_pdfs(table, sigma, r_max)
    peaks = {"radii": table["radii"]}
    peaks.update((label, table[label] - b) for label, b in baseline(table["radii"]).items())
    out = broaden_pdfs(peaks, sigma, r_max)
    for label, b in baseline(out["radii"]).items():
        out[label] = out[label] + b
    return out


def simulate_pdf(structure, convention, r_max, dr, sigma, histogram, radiation="xray", deuteration=D_NATURAL,
                 form_factors=True, termination=False, q_max=Q_MAX_DEFAULT, broadening="constant",
                 delta1=0.0, delta2=0.0, qbroad=0.0, corr=None):
    """Calculates a real-space function of a structure.

    Args:
        structure (Structure): Structure of which the PDF shall be calculated.
        convention (string): One of CONVENTIONS.
        r_max (float or int): Maximum r to which the PDF shall be calculated.
        dr (float): Bin width of the histogram.
        sigma (float): Standard deviation for Gaussian broadening: of every pair with
        broadening="constant", else of the pairs of sites without displacement parameters
        (they count with U_iso = sigma^2 / 2).
        histogram (Boolean): If True, no gaussian broadening is applied.
        radiation (string): "xray", "neutron" or "electron".
        deuteration (float): Percentage of D among the H atoms (neutrons).
        form_factors (Boolean): X-rays and electrons: weight the pairs with the
        Q-dependent form factors up to q_max (default; X-rays: Waasmaier & Kirfel,
        electrons: Lobato & Van Dyck), with the exact method of Masson & Thomas
        (2013), or with their constant values at Q = 0 (X-rays: b = Z r_e) if False.
        termination (Boolean): Include the termination ripples of a Fourier
        transform up to q_max.
        q_max (float): Maximum Q in A^-1 of the form factors and the termination.
        broadening (string): "constant" (default): sigma for every pair; "adp": the width
        of every pair follows from the displacement parameters of both sites (pdf.pair_msd()).
        delta1, delta2, qbroad (float): r dependence of the widths (pdf.width_factor()).
        corr (tuple): Correlation coefficients of the motion of the pairs 1, 2 and 3 bonds
        apart (pdf.bond_factor()); None or zeros: not correlated.

    Returns:
        dictionary: Table of the (broadened) function and its partials.
        float: Number density of the material.
        float: <b_coh>^2 in barn (electrons: A^2).
    """
    form_factors = form_factors and radiation in FORM_FACTORS
    in_q = (form_factors or termination) and not histogram and convention != "N_r"
    if in_q and not 0 < q_max <= Q_MAX_FIT:
        raise ValueError(f"Q max must be between 0 and {Q_MAX_FIT:.1f} Å⁻¹ (range of the form factors).")
    if broadening not in ("adp", "constant"):
        raise ValueError(f"Unknown broadening {broadening}")
    use_adp = broadening == "adp" and bool(structure.has_adp.any())
    # a width per pair: from displacement parameters, or r-dependent; else one sigma for all
    corr = tuple(corr or ())
    if not all(0 <= c < 1 for c in corr) or len(corr) > BONDS_MAX:
        raise ValueError(f"Give at most {BONDS_MAX} bond correlations, each at least 0 and below 1.")
    bonded = any(corr)
    widths = not histogram and (use_adp or bonded or any((delta1, delta2, qbroad)))
    # the Gaussians reach about 6 sigma beyond r_max; the termination ripples further
    sigma_max = max_width(structure if use_adp else None, sigma, r_max, delta1, delta2, qbroad) if widths else sigma
    r_extra = 0.0 if histogram else max(1.0, 6 * sigma_max, R_EXTRA_Q if in_q else 0.0)
    if widths:
        table, rho, cells = gen_R_r(structure, r_max, dr=dr, radiation=radiation, r_extra=r_extra,
                                    deuteration=deuteration, cells=True, adp=use_adp, bonds=bonded)
    else:
        table, rho = gen_R_r(structure, r_max, dr=dr, radiation=radiation, r_extra=r_extra, deuteration=deuteration)
    weights, mean_b2 = pair_weights(structure, radiation, deuteration)
    # N(r) is given as total only (convert_R_r())
    labels = ["total"] if convention == "N_r" else partial_labels(table) + ["total"]
    baseline = lambda r: baselines(convention, r, rho, weights, mean_b2, labels)
    width_args = dict(sigma=sigma, delta1=delta1, delta2=delta2, qbroad=qbroad, corr=corr)
    if widths and in_q:
        try:
            ratios = form_factor_ratios(structure, radiation) if form_factors else None
        except ValueError as e:
            raise ValueError(f"{e} Use the constant f(0) instead (--form-factors constant).")
        peaks = q_broaden_widths(cells, dr, r_max=r_max, q_max=q_max, termination=termination, ratios=ratios,
                                 **width_args)
        out = convert_peaks(peaks, convention, rho, mean_b2)
        for label, b in baseline(out["radii"]).items():
            out[label] = out[label] + b
        return out, rho, mean_b2
    if widths:
        x = np.linspace(0, r_max, int(round(r_max / OUT_STEP)) + 1)
        if convention == "N_r":
            # integral of the broadened unweighted RDF(r)
            rdf = {label: {**c, "w": c["w"] / weights[label]["bb"]} for label, c in cells.items()}
            density = width_broaden(rdf, x, dr=dr, **width_args)["total"]
            return {"radii": x, "total": np.r_[0, np.cumsum((density[1:] + density[:-1]) / 2) * OUT_STEP]}, rho, mean_b2
        a = lambda r: linear_terms(convention, r, rho, mean_b2)[0]
        out = width_broaden(cells, x, factor=a, dr=dr, **width_args)
        for label, b in baseline(x).items():
            out[label] = out[label] + b
        return out, rho, mean_b2
    if in_q:
        try:
            ratios = form_factor_ratios(structure, radiation) if form_factors else None
        except ValueError as e:
            raise ValueError(f"{e} Use the constant f(0) instead (--form-factors constant).")
        # peaks of G(r) (R(r)/r), broadened in reciprocal space, then converted
        radii = table["radii"]
        peaks = {"radii": radii}
        peaks.update((label, table[label] / radii) for label in partial_labels(table))
        out = convert_peaks(q_broaden(peaks, sigma, r_max, q_max, termination, ratios), convention, rho, mean_b2)
        for label, b in baseline(out["radii"]).items():
            out[label] = out[label] + b
        return out, rho, mean_b2
    converted = convert_R_r(table, rho, convention, weights, mean_b2)
    return broaden_or_truncate(converted, sigma, r_max, histogram, baseline), rho, mean_b2


def show_in_gui(args, text):
    """Shows the structure and its PDF in the graphical user interface, with the settings of the
    command line, until Ctrl+C is pressed."""
    from .server import serve
    settings = {"pdf_type": args.pdf_type, "radiation": args.radiation, "r_max": args.r_max,
                "dr": args.bin_width, "sigma": args.sigma, "histogram": args.histogram,
                "deuteration": args.deuteration, "form_factors": args.form_factors == "Q",
                "termination": args.termination, "q_max": args.qmax, "broadening": args.broadening,
                "delta1": args.delta1, "delta2": args.delta2, "qbroad": args.qbroad,
                "bond_corr": list(args.bond_corr) + [0.0] * (BONDS_MAX - len(args.bond_corr))}
    preload = {"file": os.path.basename(args.input_file), "text": text, "settings": settings}
    serve(preload=preload)


def main(args):
    """This function gets executed when the xPDFsim command is run."""
    print(" ")
    try:
        print(f"Input file received: {args.input_file}\n")
        with open(args.input_file, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
        structure = read_structures(text)[0][0][1]
    except FileNotFoundError:
        print(f"Error: The file '{args.input_file}' was not found.", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error: The file could not be read as a CIF file: {e}", file=sys.stderr)
        sys.exit(1)

    print("\nSuccessfully processed input file.\n")
    if args.broadening == "adp" and not args.histogram:
        missing = [label for label, kind in zip(structure.labels, structure.adp_kind) if kind is None]
        if len(missing) == len(structure):
            print(f"Note: the CIF contains no (valid) displacement parameters; every pair is broadened "
                  f"with sigma = {args.sigma:g} A.\n")
        elif missing:
            labels = list(dict.fromkeys(missing))
            print(f"Note: {len(missing)} of {len(structure)} sites have no displacement parameters "
                  f"({', '.join(labels[:12])}{', ...' if len(labels) > 12 else ''}); they count with "
                  f"U = sigma^2/2 = {args.sigma**2 / 2:.4g} A^2.\n")
    r_zero = 0.0 if args.histogram else zero_width_radius(args.delta1, args.delta2, args.qbroad)
    if r_zero:
        r_min = shortest_distance(structure, r_zero + 0.5)
        if r_min is not None and r_min < r_zero:
            print(f"Note: with delta1 = {args.delta1:g} and delta2 = {args.delta2:g}, the widths of the pairs closer "
                  f"than {r_zero:.2f} A (the shortest is {r_min:.2f} A) would be zero; they get the "
                  f"smallest width {SIGMA_MIN:g} A. 1 - delta1/r - delta2/r^2 should stay well above 0 at the "
                  f"shortest distance.\n")
    if args.termination and (args.histogram or args.pdf_type == "N_r"):
        print("Note: --termination acts on the broadened functions except N(r); it is ignored here.\n")
    try:
        table, rho, mean_b2 = simulate_pdf(structure, args.pdf_type, args.r_max,
                                           args.bin_width, args.sigma,
                                           args.histogram, args.radiation, args.deuteration,
                                           args.form_factors == "Q", args.termination, args.qmax,
                                           args.broadening, args.delta1, args.delta2, args.qbroad,
                                           args.bond_corr)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

    if args.output:
        compound = os.path.splitext(os.path.basename(args.input_file))[0]
        suffix = "" if args.radiation == "xray" else f"_{args.radiation}"
        if args.radiation == "neutron" and args.deuteration != D_NATURAL and "H" in structure.composition():
            suffix += f"_D{args.deuteration:g}"
        broadened, in_q = not args.histogram, not args.histogram and args.pdf_type != "N_r"
        # X-rays and electrons: f(Q) up to Q max (default) or the constant f(0)
        form_factors = args.radiation in FORM_FACTORS and args.form_factors == "Q"
        if in_q and args.radiation in FORM_FACTORS and not form_factors:
            suffix += "_constf"
        if broadened:
            # widths from the displacement parameters, and their r dependence
            if args.broadening == "adp" and structure.has_adp.any():
                suffix += "_adp"
            if any(args.bond_corr):
                corr = list(args.bond_corr)
                while not corr[-1]:
                    corr.pop()
                suffix += "_bc" + "-".join(f"{c:g}" for c in corr)
            for name, value in (("d1", args.delta1), ("d2", args.delta2), ("qb", args.qbroad)):
                if value:
                    suffix += f"_{name}{value:g}"
        if in_q and args.termination:
            suffix += "_term"
        if in_q and (form_factors or args.termination):
            suffix += f"_Qmax{args.qmax:g}"
        filename = f"{compound}_{args.pdf_type}{suffix}.csv"
        write_csv(table, filename)
        print(f"Output file saved as {filename}" + (f" (unit: {unit(args.pdf_type, args.radiation)})"
                                                    if unit(args.pdf_type, args.radiation) else ""))
        print(" ")
    if not args.no_plot:
        print("Plotting in the browser...\n")
        show_in_gui(args, text)
    print("Done\n")


def non_negative_float(value):
    """argparse type that only accepts floats of at least zero."""
    number = float(value)
    if not number >= 0:
        raise argparse.ArgumentTypeError(f"{value} is not a number of at least 0")
    return number


def correlation(value):
    """argparse type for a correlation coefficient: at least 0 and below 1."""
    number = float(value)
    if not 0 <= number < 1:
        raise argparse.ArgumentTypeError(f"{value} is not a correlation coefficient (at least 0, below 1)")
    return number


def positive_float(value):
    """argparse type that only accepts floats larger than zero."""
    number = float(value)
    if number <= 0:
        raise argparse.ArgumentTypeError(f"{value} is not a positive number")
    return number


def percentage(value):
    """argparse type that only accepts numbers from 0 to 100."""
    number = float(value)
    if not 0 <= number <= 100:
        raise argparse.ArgumentTypeError(f"{value} is not between 0 and 100")
    return number


def cli():
    """Command line interface function."""
    parser = argparse.ArgumentParser(description="xPDFsim: simulation of X-ray, neutron and electron pair distribution functions (PDFs) from CIF files")

    # Specification of input file path
    parser.add_argument("input_file", help="CIF file")

    # Optional arguments
    parser.add_argument("-o", "--output",
                        action="store_true",
                        help="Optional: if set, pdfs will be written to a csv file in the current directory")

    parser.add_argument("-p", "--pdf_type",
                        type=str,
                        default="g_r",
                        choices=list(CONVENTIONS),
                        help="Type of PDF to be simulated, as defined by Peterson et al., J. Appl. Cryst. 54, 317 (2021). Options: G_r, g_r, D_r, GK_r, R_r, rho_r, T_r, N_r. Default: g_r")
    
    parser.add_argument("--radiation",
                        default="xray",
                        choices=list(RADIATIONS),
                        help="Radiation whose scattering lengths weight the pairs: xray (b = r_e f(Q)), neutron (coherent scattering lengths) or electron (b = f_e(Q), electron form factors of Lobato & Van Dyck 2014, kinematical; <b>^2 in A^2 = 1e8 barn). Default: xray")

    parser.add_argument("--deuteration",
                        type=percentage,
                        default=D_NATURAL,
                        help=f"Neutrons: percentage of D among the H atoms of the structure (sites given as D stay D). Default: {D_NATURAL:g} (natural abundance)")

    parser.add_argument("--form-factors",
                        choices=["Q", "constant"],
                        default="Q",
                        help="X-rays and electrons: Q weights the atom pairs with the Q-dependent atomic form factors f(Q) (X-rays: Waasmaier & Kirfel 1995; electrons: Lobato & Van Dyck 2014), whose Q dependence is included exactly up to --qmax with the method of Masson & Thomas, J. Appl. Cryst. 46, 461 (2013); constant uses their values at Q = 0 at all Q (X-rays: f = Z, b = Z r_e). Default: Q")

    parser.add_argument("--termination",
                        action="store_true",
                        help="Include the termination ripples of a Fourier transform up to --qmax (all radiations)")

    parser.add_argument("--qmax",
                        type=positive_float,
                        default=Q_MAX_DEFAULT,
                        help=f"Maximum Q in 1/Angstrom of the form factors f(Q) and of --termination (at most {Q_MAX_FIT:.1f}). Default: {Q_MAX_DEFAULT:g}")

    parser.add_argument("-r", "--r_max",
                        type=positive_float,
                        default=20,
                        help="Maximum distance in Angstrom to which the PDF will be calculated. Default: 20")
    
    parser.add_argument("-V", "--version", action="version", version=f"xPDFsim {version()}")

    parser.add_argument("-s", "--sigma",
                        type=positive_float,
                        default=0.1,
                        help="Standard deviation in Angstrom of the Gaussian peaks: of every pair with --broadening constant, "
                             "else of the pairs of atoms without displacement parameters (they count with U = sigma^2/2). Default: 0.1")

    parser.add_argument("--broadening",
                        choices=["adp", "constant"],
                        default="constant",
                        help="Widths of the peaks: constant gives every pair the width --sigma; adp takes them from the "
                             "displacement parameters of both atoms in the CIF (sigma^2 = u.U_i.u + u.U_j.u along the pair u). "
                             "Default: constant")

    parser.add_argument("--bond-corr",
                        type=correlation,
                        nargs="+",
                        default=[],
                        metavar="RHO",
                        help="Correlated motion of the atoms 1, 2 and 3 bonds apart (bonds as in the viewer, from the "
                             "covalent radii): their widths are sigma^2 = msd (1 - rho_n), e.g. --bond-corr 0.9 0.8 0.7 "
                             "for rigid organic linkers. One to three values from 0 to below 1; missing ones are 0. "
                             "Default: no correlation")

    parser.add_argument("--delta1",
                        type=non_negative_float,
                        default=0.0,
                        help="r dependence of the widths (correlated motion, high temperature): sigma^2 = msd (1 - delta1/r "
                             "- delta2/r^2 + qbroad^2 r^2), as in PDFgui. In Angstrom. Default: 0")

    parser.add_argument("--delta2",
                        type=non_negative_float,
                        default=0.0,
                        help="r dependence of the widths (correlated motion, low temperature), see --delta1. In Angstrom^2. Default: 0")

    parser.add_argument("--qbroad",
                        type=non_negative_float,
                        default=0.0,
                        help="r dependence of the widths (noise at high Q), see --delta1. In 1/Angstrom. Default: 0")
    
    parser.add_argument("-his", "--histogram",
                        action="store_true",
                        help="If set, gaussian broadening is disabled and the raw histogram will be plotted/exported.")

    parser.add_argument("--no-plot",
                        action="store_true",
                        help="Do not show the result in the browser (e.g. for scripts that only write csv files with -o).")

    parser.add_argument("-b", "--bin_width",
                        type=positive_float,
                        default=0.01,
                        help="Rarely worth changing. Width of the bins of the PDF histogram in Angstrom. Default: 0.01")

    args = parser.parse_args()
    if len(args.bond_corr) > BONDS_MAX:
        parser.error(f"--bond-corr takes at most {BONDS_MAX} values (1, 2 and 3 bonds apart)")
    main(args)


if __name__ == "__main__":
    cli()
