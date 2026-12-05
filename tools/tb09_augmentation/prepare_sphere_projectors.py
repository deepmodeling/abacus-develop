"""Prepare one NC/TB09 dataset providing both atom and fit projection modes.

The dual is the weighted least-squares fit of the crystal wavefunction to the
pseudo partial waves inside the reconstruction sphere. The new beta functions
have zero ionic strength. Density projection and Hamiltonian assembly both
read the same sidecar map. Existing ionic KB and spin-orbit terms are preserved.
"""
import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.linalg import solve


def fingerprint(data):
    value = 14695981039346656037
    for byte in data:
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return f'{value:016x}'


def numbers(node):
    return np.fromstring(node.text, sep=' ')


def table(values):
    data = np.asarray(values).ravel()
    return '\n' + '\n'.join(' '.join(f'{v:.16e}' for v in data[i:i+4])
                            for i in range(0, data.size, 4)) + '\n'


def duals(radial, angular, mesh, weight_shape):
    r, measure = radial[:, :2].T
    # Sidecar weights include r^2 dr, so the sum is exactly R^3/3.
    radius = np.cbrt(3 * measure.sum())
    if not 0 < r[0] < r[-1] < radius < mesh[-1]:
        raise ValueError('Inconsistent radial quadrature or UPF grid')
    partial = radial[:, 13::6]
    derivative = radial[:, 14::6]
    selected = mesh < radius
    def window(x):
        if weight_shape == 'cosine':
            return np.cos(np.pi * x / (2*radius))**2
        return (1 - (x/radius)**2)**2
    values = np.zeros((len(mesh), len(angular)))
    for l in sorted(set(angular)):
        cols = np.flatnonzero(angular == l)
        phi = partial[:, cols]
        gram = phi.T @ ((measure * window(r))[:, None] * phi)
        scale = np.sqrt(np.diag(gram))
        metric = gram / scale[:, None] / scale
        if np.linalg.cond(metric) > 1e10:
            raise ValueError(f'Rank-deficient partial waves for l={l}')
        inverse = solve(metric, np.eye(len(cols)), assume_a='pos') / scale[:, None] / scale
        weighted_duals = (phi @ inverse) * window(r)[:, None]
        np.testing.assert_allclose(weighted_duals.T @ (measure[:, None]*phi),
                                   np.eye(len(cols)), atol=2e-10, rtol=0)
        # UPF stores r*p(r). The compact C1 weight avoids an artificial surface step.
        radial_fn = CubicHermiteSpline(r, phi, derivative[:, cols])
        grid = mesh[selected]
        model = grid[:, None] * (radial_fn(grid) @ inverse) * window(grid)[:, None]
        values[np.ix_(selected, cols)] = model
        stored = CubicSpline(mesh, values[:, cols])(r) / r[:, None]
        defect = abs(stored.T @ (measure[:, None] * phi) - np.eye(len(cols))).max()
        if defect > 2e-5:
            raise ValueError(f'UPF sampling fails duality for l={l}: {defect:g}')
        print(f'  l={l}: normalized Gram condition {np.linalg.cond(metric):.2f}, stored dual defect {defect:.2g}')
    return values, radius


def prepare(source, destination, weight_shape='polynomial'):
    parent = source.read_bytes()
    root = ET.fromstring(parent)
    lines = Path(str(source)+'.tb09').read_text().splitlines(keepends=True)
    magic, checksum, label, count, smooth, slots = lines[0].split()
    spinor = magic == 'ABACUS_TB09_NC_SPIN_V2'
    if not (spinor or magic == 'ABACUS_TB09_NC_V1') or checksum != fingerprint(parent):
        raise ValueError('Expected a matched original NC/TB09 UPF and sidecar')
    angular_line = 2 if spinor else 1
    angular = np.fromstring(lines[angular_line], sep=' ', dtype=int)
    radial = np.loadtxt(lines[angular_line+1+int(smooth):])
    if len(angular) != int(count) or radial.shape != (int(slots), 10 + 6*len(angular)):
        raise ValueError('Unexpected radial table')
    cutoff = root.find('PP_HEADER')
    if cutoff.get('element','').strip() != label or (cutoff.get('has_so') == 'T') != spinor:
        raise ValueError('Inconsistent atomic label or relativistic sidecar')
    nl = root.find('PP_NONLOCAL')
    so = root.find('PP_SPIN_ORB')
    mesh = numbers(root.find('PP_MESH/PP_R'))
    functions, radius = duals(radial, angular, mesh, weight_shape)
    n = int(cutoff.get('number_of_proj'))
    ionic = nl.find('PP_DIJ')
    original_d = numbers(ionic).reshape(n, n)
    if spinor:
        raw, *original_indices = map(int, lines[1].split())
        if raw != n or len(original_indices) != len(angular):
            raise ValueError('Inconsistent number of input projectors')
        if all(not np.any(original_d[i]) for i in original_indices):
            raise ValueError('XC-only projectors are already attached to this dataset')
    else:
        if n != len(angular):
            raise ValueError('Scalar input must contain its original atomic projector set')
        original_indices = list(range(n))
    if len(set(original_indices)) != len(angular) or any(i < 0 or i >= n for i in original_indices):
        raise ValueError('Invalid atomic projector map')
    projectors = [nl.find(f'PP_BETA.{i+1}') for i in range(n)]
    relations = [so.find(f'PP_RELBETA.{i+1}') for i in range(n)] if spinor else []
    for beta in projectors:
        nl.remove(beta)
    for relation in relations:
        so.remove(relation)
    nl.remove(ionic)
    mapping = []
    for i, l in enumerate(angular):
        mapping.append(len(projectors))
        for j in ((0.5,) if l == 0 or not spinor else (l-0.5, l+0.5)):
            beta = ET.Element('PP_BETA', type='real', size=str(mesh.size), columns='4',
                              angular_momentum=str(l), cutoff_radius=f'{radius:.15e}',
                              cutoff_radius_index=str(np.searchsorted(mesh, radius)+1))
            beta.text = table(functions[:, i])
            projectors.append(beta)
            if spinor:
                relation = ET.Element('PP_RELBETA', lll=str(l), jjj=str(j))
                relation.text = '\n'
                relations.append(relation)
    # The LCAO two-centre integrator enumerates radial functions consecutively in l.
    order = sorted(range(len(projectors)), key=lambda i: int(projectors[i].get('angular_momentum')))
    inverse = np.argsort(order)
    full_d = np.zeros((len(order), len(order)))
    full_d[np.ix_(inverse[:n], inverse[:n])] = original_d
    for new, old in enumerate(order, start=1):
        beta = projectors[old]
        beta.tag = f'PP_BETA.{new}'
        beta.set('index', str(new))
        nl.append(beta)
        if spinor:
            relation = relations[old]
            relation.tag = f'PP_RELBETA.{new}'
            relation.set('index', str(new))
            so.append(relation)
    ionic.text = table(full_d)
    ionic.set('size', str(full_d.size))
    nl.append(ionic)
    cutoff.set('number_of_proj', str(len(order)))
    ET.indent(root)  # ABACUS reads separate UPF tags on separate lines.
    data = ET.tostring(root, encoding='utf-8')+b'\n'
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / source.name
    if target.resolve() == source.resolve():
        raise ValueError('Write the derived dataset to its own directory')
    atom_map = [inverse[i] for i in original_indices]
    fit_map = [inverse[i] for i in mapping]
    for indices in (atom_map, fit_map):
        if [int(projectors[order[i]].get('angular_momentum')) for i in indices] != list(angular):
            raise ValueError('Angular momentum mismatch between mapped partial waves and UPF projectors')
    if np.any(full_d[fit_map, :]) or np.any(full_d[:, fit_map]):
        raise ValueError('Auxiliary XC functions must have zero ionic strength')
    magic = 'ABACUS_TB09_NC_SPIN_V3' if spinor else 'ABACUS_TB09_NC_SCALAR_V3'
    if not spinor:
        lines.insert(1, '')
    lines[0] = f'{magic} {fingerprint(data)} {label} {count} {smooth} {slots}\n'
    lines[1] = ' '.join(map(str, [len(order), *atom_map, *fit_map])) + '\n'
    target.write_bytes(data)
    Path(str(target)+'.tb09').write_text(''.join(lines))
    print(f'{label}: sphere {radius:.6f} bohr, {n} original ionic terms, {len(order)-n} zero-strength auxiliary terms')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('upf', type=Path)
    parser.add_argument('destination', type=Path)
    parser.add_argument('--weight', choices=('polynomial','cosine'), default='polynomial',
                        help='Compact C1 radial weight; cosine is an independent sensitivity check')
    args = parser.parse_args()
    prepare(args.upf, args.destination, args.weight)
