"""Compare complete pre-ASR complex force constants from ABACUS dyn files.

This audit is independent of frequencies, ASR, LO-TO and symmetry projection.
Both calculation logs are required so an unconverged response cannot pass by
leaving behind a numerically plausible dyn file. No third-party Python modules.
"""

import argparse
import json
import math
from pathlib import Path
import re


def numbers(line, count):
    values = [float(token.replace("D", "E").replace("d", "e"))
              for token in line.split()]
    if len(values) != count or not all(math.isfinite(v) for v in values):
        raise ValueError(f"expected {count} finite numbers: {line!r}")
    return values


def read_dyn(path):
    """Read the explicit-cell format written by DFPT_Write_Dyn, strictly."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if len(lines) < 8 or lines[0].strip() != "Dynamical matrix file":
        raise ValueError(f"{path}: missing dyn header")
    header = numbers(lines[2], 9)
    ntype, nat, ibrav = header[:3]
    if (int(ntype) != ntype or int(nat) != nat or min(ntype, nat) < 1
            or ibrav != 0 or header[3] <= 0):
        raise ValueError(f"{path}: invalid atom count or unsupported cell")
    ntype, nat = int(ntype), int(nat)
    if lines[3].strip() != "Basis vectors":
        raise ValueError(f"{path}: missing basis vectors")
    cell = [v * header[3] for line in lines[4:7] for v in numbers(line, 3)]
    species = []
    for i in range(ntype):
        match = re.fullmatch(r"\s*(\d+)\s+'([^']+)'\s+(\S+)\s*", lines[7 + i])
        if match is None or int(match[1]) != i + 1:
            raise ValueError(f"{path}: malformed species table")
        mass = numbers(match[3], 1)[0]
        if mass <= 0:
            raise ValueError(f"{path}: invalid mass")
        species.append((match[2], mass))
    atoms = []
    for i in range(nat):
        atom = numbers(lines[7 + ntype + i], 5)
        if atom[0] != i + 1 or int(atom[1]) != atom[1] or not 1 <= atom[1] <= ntype:
            raise ValueError(f"{path}: invalid atom order or species")
        atoms.append((int(atom[1]), [v * header[3] for v in atom[2:]]))
    start = 7 + ntype + nat
    while start < len(lines) and not lines[start].strip():
        start += 1
    if start == len(lines) or lines[start].strip() != "Dynamical  Matrix in cartesian axes":
        raise ValueError(f"{path}: missing matrix section")
    start += 1
    while start < len(lines) and not lines[start].strip():
        start += 1
    q_match = re.fullmatch(r"\s*q\s*=\s*\(([^)]+)\)\s*", lines[start])
    if q_match is None:
        raise ValueError(f"{path}: missing Cartesian q")
    q_cart = [v * 2 * math.pi / header[3] for v in numbers(q_match[1], 3)]
    blocks = {}
    position = start + 1
    while position < len(lines):
        line = lines[position].strip()
        position += 1
        if not line:
            continue
        if line.startswith(("Dielectric Tensor", "Effective Charges", "Diagonalizing")):
            break
        block = re.fullmatch(r"(\d+)\s+(\d+)", line)
        if block is None:
            raise ValueError(f"{path}: unexpected matrix content: {line!r}")
        key = (int(block[1]), int(block[2]))
        if min(key) < 1 or max(key) > nat or key in blocks:
            raise ValueError(f"{path}: duplicate or invalid atom block {key}")
        rows = []
        for _ in range(3):
            if position >= len(lines):
                raise ValueError(f"{path}: truncated atom block {key}")
            row = numbers(lines[position], 6)
            rows.append([complex(row[j], row[j + 1]) for j in range(0, 6, 2)])
            position += 1
        blocks[key] = rows
    if len(blocks) != nat * nat:
        raise ValueError(f"{path}: incomplete matrix: {len(blocks)}/{nat * nat} blocks")
    matrix = [[blocks[(a + 1, b + 1)][i][j]
               for b in range(nat) for j in range(3)]
              for a in range(nat) for i in range(3)]
    return {"cell": cell, "species": species, "atoms": atoms,
            "q_cart_bohr_inverse": q_cart, "matrix": matrix}


def compare(left, right, atol, rtol):
    if not all(math.isfinite(v) and v >= 0 for v in (atol, rtol)):
        raise ValueError("comparison tolerances must be finite and nonnegative")
    if left["species"] != right["species"] or len(left["atoms"]) != len(right["atoms"]):
        raise ValueError("species, masses or atom counts differ")
    for label in ("cell", "q_cart_bohr_inverse"):
        if any(abs(a - b) > 1e-8 for a, b in zip(left[label], right[label])):
            raise ValueError(f"different {label}; align physical q and cell first")
    for a, b in zip(left["atoms"], right["atoms"]):
        if a[0] != b[0] or any(abs(x - y) > 1e-8 for x, y in zip(a[1], b[1])):
            raise ValueError("different atom order or position convention")
    entries = [(a, b) for ra, rb in zip(left["matrix"], right["matrix"])
               for a, b in zip(ra, rb)]
    maximum = max(abs(a - b) for a, b in entries)
    norm = math.sqrt(sum(abs(b) ** 2 for _, b in entries))
    error = math.sqrt(sum(abs(a - b) ** 2 for a, b in entries))
    # Every complex element must pass, including off-diagonal imaginary parts.
    passed = all(abs(a - b) <= atol + rtol * abs(b) for a, b in entries)
    relative = error / norm if norm else (0.0 if error == 0 else None)
    return {"passed": passed, "max_abs_ry_bohr2": maximum,
            "relative_frobenius": relative, "atol": atol, "rtol": rtol}


def validate_log(path):
    text = Path(path).read_text(encoding="utf-8")
    if ("DFPT phonon frequencies at q #" not in text
            or re.search(r"NOT\s+converged|did not converge|WARNING_QUIT|not insulating", text, re.I)):
        raise ValueError(f"{path}: missing completed response or reported failure")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left")
    parser.add_argument("right")
    parser.add_argument("--left-log", required=True)
    parser.add_argument("--right-log", required=True)
    parser.add_argument("--atol", type=float, required=True)
    parser.add_argument("--rtol", type=float, required=True)
    args = parser.parse_args()
    try:
        validate_log(args.left_log)
        validate_log(args.right_log)
        result = compare(read_dyn(args.left), read_dyn(args.right), args.atol, args.rtol)
    except (ValueError, IndexError, OSError) as error:
        parser.exit(2, f"DFPT matrix audit failed: {error}\n")
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
