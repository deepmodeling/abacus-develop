#!/usr/bin/env python3
"""Exercise the excitation-state writer and spectrum reader with identical MPI layouts."""

import argparse
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


RANKS = 2
CASES = Path(__file__).resolve().parent


def run_solver(command, case, label, expected_error=None):
    result = subprocess.run(
        command,
        cwd=case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"),
    )
    (case / f"{label}.log").write_text(result.stdout)
    if expected_error is None:
        success = result.returncode == 0 and "TOTAL  Time" in result.stdout
    else:
        success = result.returncode != 0 and expected_error in result.stdout
    if not success:
        raise RuntimeError(f"{label} failed (exit {result.returncode}):\n{result.stdout}")


def write_input(case, template, **updates):
    lines = template.splitlines()
    for index, line in enumerate(lines):
        fields = line.split(maxsplit=1)
        if fields and fields[0] in updates:
            key = fields[0]
            lines[index] = f"{key:<24} {updates.pop(key)}"
    lines.extend(f"{key:<24} {value}" for key, value in updates.items())
    (case / "INPUT").write_text("\n".join(lines) + "\n")


def check_excitation_files(output, energies, amplitudes):
    files = [output / f"Excitation_Energy_{channel}.dat" for channel in energies]
    files.extend(
        output / f"Excitation_Amplitude_{channel}_{rank}.dat"
        for channel in amplitudes
        for rank in range(1, RANKS + 1)
    )
    for path in files:
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"missing or empty excitation file: {path}")


def transitions(path):
    data = []
    for line in path.read_text().splitlines():
        if "Excitation amplitude" in line:
            break
        fields = line.split()
        if len(fields) == 7 and fields[0].isdigit():
            data.append((float(fields[1]), float(fields[-1])))
    return data


def check_round_trip(case, channels, states):
    for channel in channels:
        name = f"trans_analysis_{channel}.dat"
        before = transitions(case / "OUT.autotest" / name)
        after = transitions(case / "OUT.readback" / name)
        if len(before) != states or len(after) != states:
            raise RuntimeError(f"{channel}: expected {states} transitions in both runs")
        for state, (expected, actual) in enumerate(zip(before, after)):
            for want, got in zip(expected, actual):
                if not (math.isfinite(want) and math.isclose(want, got, rel_tol=1e-5, abs_tol=1e-7)):
                    raise RuntimeError(f"{channel}, state {state}: expected {expected}, got {actual}")


def stage_case(root, name):
    source = CASES / name
    case = root / "08_RI" / name
    case.mkdir()
    for filename in ("KPT", "STRU"):
        shutil.copyfile(source / filename, case / filename)
    return source, case


def test_lr(command, root):
    source, case = stage_case(root, "lr_excitation_io")
    shutil.copyfile(source / "INPUT.write", case / "INPUT")
    run_solver(command, case, "lr-write")

    output = case / "OUT.autotest"
    energy_file = output / "Excitation_Energy_singlet.dat"
    energies = [float(value) for value in energy_file.read_text().split()]
    if len(energies) != 1 or not math.isfinite(energies[0]) or energies[0] <= 0:
        raise RuntimeError(f"invalid LR excitation energy: {energies}")
    amplitudes = []
    for rank in range(1, RANKS + 1):
        # Ranks with no particle-hole pairs correctly write an empty shard.
        shard = output / f"Excitation_Amplitude_singlet_{rank}.dat"
        amplitudes.extend(float(value) for value in shard.read_text().split())
    if len(amplitudes) != 1 or not math.isclose(abs(amplitudes[0]), 1.0, abs_tol=1e-8):
        raise RuntimeError(f"invalid LR excitation amplitude: {amplitudes}")

    shutil.copyfile(source / "INPUT.read", case / "INPUT")
    run_solver(command, case, "lr-read")
    check_round_trip(case, ("singlet_tda",), 1)

    energy_file.unlink()
    run_solver(
        command,
        case,
        "lr-missing-energy",
        f"Failed to read excitation energies from OUT.autotest/{energy_file.name}",
    )

    blocked_energy = Path("OUT.blocked") / energy_file.name
    (case / blocked_energy).mkdir(parents=True)
    write_input(case, (source / "INPUT.write").read_text(), suffix="blocked")
    run_solver(
        command,
        case,
        "lr-blocked-energy",
        f"Failed to write {blocked_energy}",
    )


def test_bse(command, root):
    source, case = stage_case(root, "bse_lr_multik")
    shutil.copytree(source / "librpa.d", case / "librpa.d")
    template = (source / "INPUT").read_text()
    write_input(case, template, bse_tda="both", out_wfc_lr=1)
    run_solver(command, case, "bse-write")

    spins = ("singlet", "triplet")
    energies = list(spins) + [f"full_{spin}" for spin in spins]
    amplitudes = list(spins) + [
        f"full_{component}_{spin}" for component in ("X", "Y") for spin in spins
    ]
    output = case / "OUT.autotest"
    check_excitation_files(output, energies, amplitudes)

    write_input(case, template, bse_tda="both", lr_solver="spectrum",
                suffix="readback", read_file_dir="OUT.autotest")
    run_solver(command, case, "bse-read")
    check_round_trip(case, [f"{spin}_{kind}" for spin in spins for kind in ("tda", "full")], 8)

    missing_y = output / "Excitation_Amplitude_full_Y_singlet_2.dat"
    missing_y.unlink()
    run_solver(
        command,
        case,
        "bse-missing-y",
        f"Failed to read BSE excitation amplitudes from OUT.autotest/{missing_y.name}",
    )

    blocked_y = Path("OUT.blocked") / missing_y.name
    (case / blocked_y).mkdir(parents=True)
    write_input(case, template, bse_tda="both", out_wfc_lr=1, suffix="blocked")
    run_solver(
        command,
        case,
        "bse-blocked-y",
        f"Failed to write BSE excitation amplitudes to {blocked_y}",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abacus", type=Path, required=True)
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--mpi-np-flag", default="-np")
    parser.add_argument("--mpi-preflag", action="append", default=[])
    parser.add_argument("--mpi-postflag", action="append", default=[])
    parser.add_argument("--enable-bse", action="store_true")
    args = parser.parse_args()

    command = [
        args.mpirun, args.mpi_np_flag, str(RANKS),
        *args.mpi_preflag, str(args.abacus.resolve()), *args.mpi_postflag,
    ]
    with tempfile.TemporaryDirectory(prefix="abacus-excitation-io-") as temp_dir:
        root = Path(temp_dir)
        (root / "08_RI").mkdir()
        (root / "PP_ORB").symlink_to(CASES.parent / "PP_ORB", target_is_directory=True)
        test_lr(command, root)
        if args.enable_bse:
            test_bse(command, root)


if __name__ == "__main__":
    main()
