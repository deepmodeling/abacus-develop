#!/usr/bin/env python3
"""Check and plot PW Lowdin spectra by species and angular momentum.

python3 plot_pdos.py OUT.Si_pw_pdos --output Si_pw_pdos.png
python3 plot_pdos.py OUT.Si_pw_pdos --atoms 1 --species Si --check-only
"""

import argparse
from pathlib import Path
import re

import numpy as np


def read_spectrum(path):
    dtype = [('energy', float), ('atom', int), ('species', 'U64'),
             ('l', int), ('zeta', int), ('m', int), ('pdos', float)]
    rows = np.atleast_1d(np.loadtxt(str(path), dtype=dtype))
    if not len(rows) or not np.all(np.isfinite(rows['pdos'])):
        raise ValueError('Empty or nonfinite PDOS: {}'.format(path))
    if np.any(rows['pdos'] < 0):
        raise ValueError('Negative orbital PDOS: {}'.format(path))
    header = path.read_text().splitlines()[:3]
    fermi = next(float(line.split()[-1]) for line in header if 'E_Fermi_eV' in line)
    energies, bins = np.unique(rows['energy'], return_inverse=True)
    return rows, energies, bins, fermi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='ABACUS output or its DOS directory')
    parser.add_argument('--output', type=Path, default=Path('pw_pdos.png'))
    parser.add_argument('--atoms', type=int, nargs='+', help='One-based atom indices')
    parser.add_argument('--species', nargs='+', help='Species labels to display')
    parser.add_argument('--window', type=float, nargs=2, default=(-15, 12), metavar=('MIN', 'MAX'))
    parser.add_argument('--title', default='PW / NAO Löwdin projected density of states')
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    directory = args.directory
    if (directory / 'DOS').is_dir():
        directory = directory / 'DOS'
    paths = sorted(directory.glob('pw_pdos_s[12].txt'))
    if not paths:
        parser.error('No pw_pdos_s{spin}.txt found in {}'.format(directory))
    spectra = []
    for path in paths:
        spin = int(re.search(r'_s(\d+)\.txt$', path.name).group(1))
        rows, energies, bins, fermi = read_spectrum(path)
        totals = np.loadtxt(str(directory / 'pw_pdos_totals{}.txt'.format(spin)))
        summed = np.bincount(bins, weights=rows['pdos'], minlength=len(energies))
        np.testing.assert_allclose(energies, totals[:, 0], atol=1e-10, rtol=1e-12)
        np.testing.assert_allclose(summed, totals[:, 2], atol=1e-9, rtol=1e-9)
        np.testing.assert_allclose(totals[:, 1], totals[:, 2] + totals[:, 3], atol=1e-9, rtol=1e-9)
        if np.any(totals[:, 3] < -1e-5):
            raise ValueError('Atomic subspace weight exceeds total DOS')
        print('spin {}: TDOS integral {:.8f}; projected {:.8f}; residual {:.8f}'.format(
            spin, np.trapz(totals[:, 1], energies), np.trapz(totals[:, 2], energies),
            np.trapz(totals[:, 3], energies)))
        selected = np.ones(len(rows), dtype=bool)
        if args.atoms:
            selected &= np.isin(rows['atom'], args.atoms)
        if args.species:
            selected &= np.isin(rows['species'], args.species)
        if not np.any(selected):
            parser.error('The atom/species selection is empty')
        channels = {}
        for species, l in sorted(set(zip(rows['species'][selected], rows['l'][selected]))):
            mask = selected & (rows['species'] == species) & (rows['l'] == l)
            channels[(species, l)] = np.bincount(bins[mask], weights=rows['pdos'][mask], minlength=len(energies))
        spectra.append((spin, energies - fermi, totals, channels))
    print('PASS: nonnegative orbitals, orbital sum and TDOS = projected + residual')
    if args.check_only:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 5.4))
    palette = plt.get_cmap('tab10')
    keys = sorted(set(key for _, _, _, channels in spectra for key in channels))
    for spin, energies, totals, channels in spectra:
        sign = -1 if spin == 2 else 1
        suffix = '' if len(spectra) == 1 else ' spin {}'.format(spin)
        ax.plot(energies, sign * totals[:, 1], color='#333333', lw=1.3,
                linestyle='--', label='Total DOS' + suffix)
        for key in keys:
            if key not in channels:
                continue
            species, l = key
            shell = 'spdfghik'[l] if l < 8 else 'l={}'.format(l)
            label = '{} {}'.format(species, shell) + suffix
            ax.plot(energies, sign * channels[key], lw=1.6,
                    color=palette(keys.index(key) % 10),
                    linestyle='-' if spin == 1 else ':', label=label)
    ax.axvline(0, color='#777777', lw=0.8)
    ax.axhline(0, color='#777777', lw=0.6)
    ax.set_xlim(args.window)
    ax.set_xlabel(r'$E-E_F$ (eV)')
    ax.set_ylabel('DOS (states / eV / cell)')
    ax.set_title(args.title)
    ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(1.02, 1), borderaxespad=0, fontsize=9)
    ax.grid(axis='y', alpha=0.15)
    fig.tight_layout()
    fig.savefig(str(args.output), dpi=180)
    print('Saved {}'.format(args.output.resolve()))


if __name__ == '__main__':
    main()
