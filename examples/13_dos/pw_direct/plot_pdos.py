#!/usr/bin/env python3
"""Plot native LCAO/PW NumPy PDOS by atom, species and angular momentum.

Run PW ABACUS with out_dos 4 (LCAO: out_dos 2). --fermi is the Fermi energy from the running log (eV).
"""
import argparse
from pathlib import Path
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--output', type=Path, default=Path('pdos.png'))
    parser.add_argument('--fermi', type=float, default=0.0)
    parser.add_argument('--atoms', type=int, nargs='+')
    parser.add_argument('--species', nargs='+')
    parser.add_argument('--window', type=float, nargs=2, default=(-15, 12))
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    directory = args.directory
    if (directory / 'DOS').is_dir():
        directory /= 'DOS'
    rows = np.load(directory / 'pdos.npy', allow_pickle=False)
    total = np.load(directory / 'dos.npy', allow_pickle=False)
    npoints = rows['pdos'].shape[-1]
    energy = rows['energy_min_eV'][0] + np.arange(npoints) * rows['energy_step_eV'][0]
    np.testing.assert_allclose(energy, total['energy_eV'], atol=1e-6, rtol=0)
    if not np.all(np.isfinite(rows['pdos'])):
        raise ValueError('Nonfinite PDOS')
    labels = np.char.decode(rows['species'], 'utf-8')
    mask = np.ones(len(rows), dtype=bool)
    if args.atoms:
        mask &= np.isin(rows['atom_index'], args.atoms)
    if args.species:
        mask &= np.isin(labels, args.species)
    if not mask.any():
        parser.error('Empty atom/species selection')
    channels = {}
    for species, angular in sorted(set(zip(labels[mask], rows['l'][mask]))):
        selected = mask & (labels == species) & (rows['l'] == angular)
        channels[(species, angular)] = rows['pdos'][selected].sum(axis=0)
    print('PASS: native DOS/PDOS schemas and common energy grid')
    if args.check_only:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5))
    for spin in range(rows['pdos'].shape[1]):
        sign = -1 if spin == 1 else 1
        suffix = '' if rows['pdos'].shape[1] == 1 else f' spin {spin + 1}'
        ax.plot(energy - args.fermi, sign * total['dos_smear'][:, spin],
                color='gray', linestyle='--', label='Total DOS' + suffix)
        for (species, angular), spectrum in channels.items():
            ax.plot(energy - args.fermi, sign * spectrum[spin],
                    label=f'{species} {"spdfghik"[angular]}' + suffix)
    ax.set(xlim=args.window, xlabel=r'$E-E_F$ (eV)', ylabel='DOS (states / eV / cell)')
    ax.axvline(0, color='gray', linewidth=0.8)
    ax.axhline(0, color='gray', linewidth=0.6)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.output, dpi=180)
    print(f'Saved {args.output.resolve()}')


if __name__ == '__main__':
    main()
