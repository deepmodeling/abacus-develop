#!/usr/bin/env python3
"""Generate paired NC pseudopotentials and one-center TB09 datasets."""

import argparse
from math import factorial
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline, PchipInterpolator, make_interp_spline


def fingerprint(data):
    value = 14695981039346656037
    for byte in data:
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return f"{value:016x}"


def core_tau_profile(r, n_ae, n_ps, tau_ae, join):
    # Continue the positive Pauli contribution per core electron in r^2.
    scaled = (r / join)**2
    near = (scaled > 0.75) & (scaled < 1.30)
    spline = CubicSpline(np.log(r[near]), np.log(n_ae[near]))
    grad = spline(np.log(r[near]), 1) / r[near]
    tau_per_electron = tau_ae[near] / n_ae[near]
    von_weizsaecker = grad**2 / 8
    pauli = tau_per_electron - von_weizsaecker
    inner = np.linspace(0, join, 601)
    if np.allclose(tau_per_electron, von_weizsaecker, rtol=2e-7, atol=0):
        # A core made of one occupied spatial s orbital has zero Pauli kinetic density.
        pauli_inner = np.zeros_like(inner)
    else:
        if np.any(pauli <= 0):
            raise ValueError("Cannot continue the atomic Pauli term at the core join")
        fit = make_interp_spline(scaled[near], pauli, k=5)
        offset = (inner / join)**2 - 1
        pauli_inner = sum(fit(1.0, nu=i) * offset**i / factorial(i) for i in range(4))
    use = r <= 1.1*join
    sqrt_n = np.sqrt(n_ps[use])
    density = CubicSpline(np.r_[0, r[use]], np.r_[sqrt_n[0], sqrt_n], bc_type=((1, 0.0), "not-a-knot"))
    tau_inner = 0.5*density(inner, 1)**2 + density(inner)**2*pauli_inner
    np.testing.assert_allclose(tau_inner[-1], np.interp(join, r, tau_ae), rtol=2e-5)
    outer = np.linspace(join, min(r[-1], 8.0), 1001)
    profile = np.r_[tau_inner[:-1], PchipInterpolator(r, tau_ae)(outer)]
    if not np.all(np.isfinite(profile) & (profile >= 0)):
        raise ValueError("The smooth core kinetic density must be finite and nonnegative")
    return np.r_[inner[:-1], outer], profile


def radial_density_fields(r, n, tau, points):
    valid = n > 1e-24
    spline = CubicSpline(np.log(r[valid]), np.log(n[valid]))
    log_points = np.log(points)
    density = np.exp(spline(log_points))
    dlog = spline(log_points, 1)
    return np.column_stack((density, density*dlog/points,
                            density*(spline(log_points, 2)+dlog*(dlog+1))/points**2,
                            PchipInterpolator(r, tau)(points)))


def radial_wave_fields(r, samples, ell, points):
    # Spherical part: R=u/r=r^l f(log r).
    fit = make_interp_spline(np.log(r), samples/r**(ell+1), k=5)
    x = np.log(points)
    f = fit(x)
    d = fit(x, 1)
    return np.column_stack((points**ell*f, points**(ell-1)*(ell*f+d),
                            points**(ell-2)*(fit(x, 2)+(2*ell+1)*d)))


def radial_quadrature(start, joins, order):
    end = max(joins)
    edges = sorted(set([start, *[r for r in (0.025, 0.08, 0.2, 0.45, 0.8, *joins) if start < r < end], end]))
    nodes, weights = leggauss(order)
    parts = []
    for a, b in zip(edges[:-1], edges[1:]):
        r = (0.5*(b-a))*nodes + 0.5*(b+a)
        parts.append(np.column_stack((r, (0.5*(b-a))*weights*r*r)))
    return np.concatenate(parts)


def prepare_atom(upf, atomic_dir, output, order):
    header = ET.fromstring(upf)
    metadata = header.find("PP_HEADER").attrib
    element = metadata["element"].strip()
    if (metadata["functional"].strip() != "PBE" or metadata["pseudo_type"].strip() != "NC"
            or metadata.get("has_so", "F").strip() != "F" or header.find("PP_NLCC") is None):
        raise ValueError(f"{element}: use a scalar PBE ONCV norm-conserving dataset generated with icmod=1")
    beta = [node for node in header.find("PP_NONLOCAL") if node.tag.startswith("PP_BETA.")]
    beta_l = [int(node.attrib["angular_momentum"]) for node in beta]
    pp_r = np.fromstring(header.findtext("PP_MESH/PP_R"), sep=" ")
    beta_values = np.column_stack([np.fromstring(node.text, sep=" ") for node in beta])

    with (atomic_dir / "partial_waves.dat").open() as src:
        size, count = map(int, src.readline().split())
        channels = [src.readline().split() for _ in range(count)]
        partial = np.loadtxt(src)
    ell = np.array([int(pair[0]) for pair in channels])
    joins = np.array([float(pair[1]) for pair in channels])
    if list(ell) != beta_l or partial.shape != (size, 1+2*count) or count == 0:
        raise ValueError(f"{element}: the partial-wave channels must match the UPF projectors")
    r, ae, ps = partial[:, 0], partial[:, 1::2].copy(), partial[:, 2::2].copy()
    dual_a, dual_p = np.zeros_like(ae), np.zeros_like(ps)
    for l in np.unique(ell):
        group = np.flatnonzero(ell == l)
        for col in group:
            ps[r > joins[col], col] = ae[r > joins[col], col]
        # The UPF beta and the partial wave both contain one factor of r.
        grid = np.unique(np.r_[r, pp_r[(pp_r >= r[0]) & (pp_r <= r[-1])]])
        b = CubicSpline(pp_r, beta_values[:, group], axis=0)(grid)
        u = CubicSpline(r, ps[:, group], axis=0)(grid)
        overlap = simpson(b[:, :, None] * u[:, None, :], x=grid, axis=0)
        if np.linalg.cond(overlap) > 1e5:
            raise ValueError(f"{element}: singular beta/partial-wave overlap for l={l}")
        dual = np.linalg.inv(overlap)
        dual_a[:, group] = ae[:, group] @ dual
        dual_p[:, group] = ps[:, group] @ dual
        reconstructed = simpson(b[:, :, None] * (u@dual)[:, None, :], x=grid, axis=0)
        np.testing.assert_allclose(reconstructed, np.eye(group.size), atol=1e-10)

    with (atomic_dir / "core_radial.dat").open() as src:
        join = float(src.readline().split()[-1])
        rr, n_ae, n_ps, tau_ae = np.loadtxt(src).T
    np.testing.assert_allclose(rr[:len(r)], r, rtol=1e-12)
    core_r, core_tau = core_tau_profile(rr, n_ae, n_ps, tau_ae, join)
    density_pp = np.fromstring(header.findtext("PP_NLCC"), sep=" ")
    interpolant = CubicSpline(np.r_[0, rr], np.r_[n_ps[0], n_ps])
    np.testing.assert_allclose(interpolant(pp_r), density_pp, rtol=1e-6, atol=2e-9)
    quadrature = radial_quadrature(r[0], [join, *joins], order)
    x = quadrature[:, 0]
    if x[-1] > r[-1]:
        raise ValueError(f"{element}: ONCV partial waves do not cover the augmentation sphere")
    smooth_on_rr = PchipInterpolator(core_r, core_tau)(np.minimum(rr, core_r[-1]))
    table = [quadrature, radial_density_fields(rr, n_ae, tau_ae, x),
             radial_density_fields(rr, n_ps, smooth_on_rr, x)]
    for j, l in enumerate(ell):
        table += [radial_wave_fields(r, dual_a[:, j], l, x),
                  radial_wave_fields(r, dual_p[:, j], l, x)]
    data = np.column_stack(table)
    if not np.isfinite(data).all():
        raise ValueError(f"{element}: nonfinite atomic quadrature data")

    output.mkdir(parents=True, exist_ok=True)
    target = output / f"{element}.upf"
    target.write_bytes(upf)
    with target.with_suffix(".upf.tb09").open("w") as file:
        file.write(f"ABACUS_TB09_NC_V1 {fingerprint(upf)} {element} {count} {len(core_r)} {len(x)}\n")
        file.write(" ".join(map(str, ell)) + "\n")
        np.savetxt(file, np.column_stack((core_r, core_tau)), fmt="%.15e")
        np.savetxt(file, data, fmt="%.15e")
    print(f"{element}: wrote {target} and {target}.tb09 ({count} radial projectors)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--oncvpsp", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--radial-order", type=int, default=24)
    parser.add_argument("atom_inputs", type=Path, nargs="+")
    args = parser.parse_args()
    if args.radial_order < 12:
        parser.error("--radial-order must be at least 12")
    for atom in args.atom_inputs:
        with tempfile.TemporaryDirectory(prefix="oncv-tb09-") as scratch:
            work = Path(scratch)
            # ONCV rewinds standard input when embedding the input in its UPF.
            with atom.open("rb") as source:
                process = subprocess.run([str(args.oncvpsp.resolve())], stdin=source, cwd=work,
                                         stdout=subprocess.PIPE, check=True)
            match = re.search(rb"<UPF version=.*?</UPF>", process.stdout, flags=re.S)
            if not match or not (work / "partial_waves.dat").exists() or not (work / "core_radial.dat").exists():
                raise ValueError(f"{atom}: ONCV did not emit the UPF and both TB09 radial files")
            prepare_atom(match[0] + b"\n", work, args.output_dir, args.radial_order)


if __name__ == "__main__":
    main()
