#!/usr/bin/env python3
"""Reproducible convergence and performance benchmark for CPU plane-wave ABACUS.

Compares a baseline ABACUS executable against a candidate (optimized) executable
on a small matrix of PW SCF cases and OpenMP thread counts. Every run uses a
fresh copy of the case directory, pins OpenMP threads to distinct physical
cores, records the total SCF energy and the `veff_pw` timer entry from the
ABACUS running log, and verifies that both executables converge to the same
energy before reporting speed-ups.

Usage:
    python3 examples/cpu_pw_bench/reproduce_abacus_bench.py \
        --baseline /path/to/baseline/abacus \
        --candidate /path/to/candidate/abacus \
        --out results/pw_cpu_bench \
        --omp 1 2 4 --reps 3

The script writes one JSON file per run plus `summary.json` and
`summary.md` into the output directory and exits non-zero if any run fails or
if baseline and candidate energies differ beyond `--energy-tol`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

CASES: Dict[str, Dict[str, str]] = {
    "Si2_80Ry_6k": {
        "description": "Si2 primitive cell, 80 Ry cutoff, 6x6x6 Gamma-centred k-mesh",
        "input": """INPUT_PARAMETERS
suffix              Si2_80Ry_6k
pseudo_dir          {pseudo_dir}
symmetry            1
basis_type          pw
ecutwfc             80
scf_thr             1e-7
scf_nmax            100
ks_solver           dav_subspace
device              cpu
precision           double
""",
        "kpt": """K_POINTS
0
Gamma
6 6 6 0 0 0
""",
        "stru": """ATOMIC_SPECIES
Si 28.0855 Si.pz-vbc.UPF

LATTICE_CONSTANT
10.2

LATTICE_VECTORS
0.0 0.5 0.5
0.5 0.0 0.5
0.5 0.5 0.0

ATOMIC_POSITIONS
Cartesian
Si
0.0
2
0.00 0.00 0.00 0 0 0
0.25 0.25 0.25 0 0 0
""",
    },
    "Si8_60Ry_4k": {
        "description": "Si8 conventional diamond cell, 60 Ry cutoff, 4x4x4 Gamma-centred k-mesh",
        "input": """INPUT_PARAMETERS
suffix              Si8_60Ry_4k
pseudo_dir          {pseudo_dir}
symmetry            1
basis_type          pw
ecutwfc             60
scf_thr             1e-7
scf_nmax            100
ks_solver           dav_subspace
device              cpu
precision           double
""",
        "kpt": """K_POINTS
0
Gamma
4 4 4 0 0 0
""",
        "stru": """ATOMIC_SPECIES
Si 28.0855 Si.pz-vbc.UPF

LATTICE_CONSTANT
10.2

LATTICE_VECTORS
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0

ATOMIC_POSITIONS
Direct
Si
0.0
8
0.00 0.00 0.00 0 0 0
0.00 0.50 0.50 0 0 0
0.50 0.00 0.50 0 0 0
0.50 0.50 0.00 0 0 0
0.25 0.25 0.25 0 0 0
0.25 0.75 0.75 0 0 0
0.75 0.25 0.75 0 0 0
0.75 0.75 0.25 0 0 0
""",
    },
    "Si8_gamma": {
        "description": "Si8 conventional diamond cell, 60 Ry cutoff, gamma_only=1 single k-point",
        "input": """INPUT_PARAMETERS
suffix              Si8_gamma
pseudo_dir          {pseudo_dir}
symmetry            1
basis_type          pw
gamma_only          1
ecutwfc             60
scf_thr             1e-7
scf_nmax            100
ks_solver           dav_subspace
device              cpu
precision           double
""",
        "kpt": """K_POINTS
0
Gamma
1 1 1 0 0 0
""",
        "stru": """ATOMIC_SPECIES
Si 28.0855 Si.pz-vbc.UPF

LATTICE_CONSTANT
10.2

LATTICE_VECTORS
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0

ATOMIC_POSITIONS
Direct
Si
0.0
8
0.00 0.00 0.00 0 0 0
0.00 0.50 0.50 0 0 0
0.50 0.00 0.50 0 0 0
0.50 0.50 0.00 0 0 0
0.25 0.25 0.25 0 0 0
0.25 0.75 0.75 0 0 0
0.75 0.25 0.75 0 0 0
0.75 0.75 0.25 0 0 0
""",
    },
}

ENERGY_RE = re.compile(r"FINAL_ETOT_IS\s+([-+0-9.eE]+)\s+eV")
TIMER_ROW_RE = re.compile(
    r"^\s*(\S+)\s+(\S+)\s+([0-9.]+)\s+(\d+)\s+([0-9.]+)\s+([0-9.]+)\s*$"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def physical_cores() -> List[int]:
    """Return one online logical CPU per distinct physical core, in order."""
    try:
        output = subprocess.check_output(
            ["lscpu", "--parse=CPU,CORE,SOCKET,ONLINE"], text=True
        )
    except (OSError, subprocess.CalledProcessError):
        return list(range(os.cpu_count() or 1))
    allowed = os.sched_getaffinity(0)
    seen = set()
    cpus: List[int] = []
    for line in output.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split(",")
        if len(parts) != 4 or parts[3] != "Y" or int(parts[0]) not in allowed:
            continue
        key = (parts[2], parts[1])
        if key in seen:
            continue
        seen.add(key)
        cpus.append(int(parts[0]))
    return cpus or list(range(os.cpu_count() or 1))


def parse_running_log(out_dir: Path) -> Tuple[Optional[float], Dict[str, Dict[str, float]], bool]:
    """Return energy, timer entries, and the explicit SCF convergence verdict."""
    logs = sorted(out_dir.glob("OUT.*/running_scf.log"))
    if not logs:
        return None, {}, False
    text = logs[-1].read_text(errors="ignore")
    energy = None
    for match in ENERGY_RE.finditer(text):
        energy = float(match.group(1))
    timers: Dict[str, Dict[str, float]] = {}
    in_table = False
    for line in text.splitlines():
        if "TIME STATISTICS" in line:
            in_table = True
            continue
        if in_table and line.startswith("---"):
            continue
        if in_table and not line.strip():
            if timers:
                break
            continue
        if in_table:
            match = TIMER_ROW_RE.match(line)
            if match:
                cls_name = match.group(1)
                name = match.group(2)
                key = f"{cls_name}:{name}"
                timers[key] = {
                    "seconds": float(match.group(3)),
                    "calls": int(match.group(4)),
                    "percent": float(match.group(6)),
                }
    return energy, timers, "#SCF IS CONVERGED#" in text


def write_case(case_name: str, case_dir: Path, pseudo_dir: Path) -> None:
    spec = CASES[case_name]
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "INPUT").write_text(spec["input"].format(pseudo_dir=str(pseudo_dir)))
    (case_dir / "KPT").write_text(spec["kpt"])
    (case_dir / "STRU").write_text(spec["stru"])


def run_once(
    binary: Path,
    case_name: str,
    omp: int,
    cores: Sequence[int],
    work_root: Path,
    pseudo_dir: Path,
    run_id: str,
    mpirun: Optional[str],
) -> Dict[str, object]:
    run_dir = work_root / f"{case_name}_omp{omp}_{run_id}"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    write_case(case_name, run_dir, pseudo_dir)

    cpu_list = ",".join(str(c) for c in cores[:omp])
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(omp)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_PROC_BIND"] = "close"
    env["OMP_PLACES"] = "cores"

    cmd: List[str] = []
    if mpirun:
        cmd += [mpirun, "-np", "1"]
    cmd += ["taskset", "-c", cpu_list, str(binary)]
    start = time.monotonic()
    proc = subprocess.run(
        cmd, cwd=run_dir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
    wall = time.monotonic() - start
    (run_dir / "stdout.log").write_text(proc.stdout)

    energy, timers, converged = parse_running_log(run_dir)
    veff = timers.get("Operator:veff_pw", {})
    record: Dict[str, object] = {
        "run_id": run_id,
        "case": case_name,
        "omp": omp,
        "cores": cpu_list,
        "binary": str(binary),
        "returncode": proc.returncode,
        "converged": converged,
        "wall_seconds": round(wall, 4),
        "energy_eV": energy,
        "veff_pw_seconds": veff.get("seconds"),
        "veff_pw_calls": veff.get("calls"),
        "timers": timers,
    }
    (run_dir / "run.json").write_text(json.dumps(record, indent=2))
    return record


def median(values: Sequence[float]) -> float:
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[mid]
    return 0.5 * (ordered[mid - 1] + ordered[mid])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", required=True, type=Path, help="baseline ABACUS executable")
    parser.add_argument("--candidate", required=True, type=Path, help="candidate ABACUS executable")
    parser.add_argument("--out", required=True, type=Path, help="output directory")
    parser.add_argument("--omp", nargs="+", type=int, default=[1, 2, 4])
    parser.add_argument("--reps", type=int, default=3, help="measured repetitions per configuration")
    parser.add_argument("--scf-nmax", type=int, default=100, help="SCF iteration limit (1 tests rejection of unconverged runs)")
    parser.add_argument(
        "--cases", nargs="+", default=list(CASES), choices=list(CASES)
    )
    parser.add_argument(
        "--pseudo-dir",
        type=Path,
        default=None,
        help="directory containing Si.pz-vbc.UPF (default: <repo>/tests/PP_ORB)",
    )
    parser.add_argument("--energy-tol", type=float, default=1e-8, help="max |ΔE| in eV")
    args = parser.parse_args()
    if args.reps < 1 or args.scf_nmax < 1 or any(n < 1 for n in args.omp) or not math.isfinite(args.energy_tol) or args.energy_tol <= 0:
        parser.error("reps, scf-nmax, thread counts, and energy tolerance must be positive")
    for case in CASES.values():
        case["input"] = case["input"].replace("scf_nmax            100", f"scf_nmax            {args.scf_nmax}")

    baseline = args.baseline.resolve()
    candidate = args.candidate.resolve()
    out_dir = args.out.resolve()
    if args.pseudo_dir is None:
        repo_root = Path(__file__).resolve().parents[2]
        pseudo_dir = repo_root / "tests" / "PP_ORB"
    else:
        pseudo_dir = args.pseudo_dir.resolve()
    if not (pseudo_dir / "Si.pz-vbc.UPF").is_file():
        print(f"ERROR: Si.pz-vbc.UPF not found in {pseudo_dir}", file=sys.stderr)
        return 2
    for binary in (baseline, candidate):
        if not binary.is_file():
            print(f"ERROR: executable not found: {binary}", file=sys.stderr)
            return 2

    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    cores = physical_cores()
    work_root = out_dir / "runs"
    work_root.mkdir(parents=True, exist_ok=True)

    environment = {
        "cpu_physical_cores": cores,
        "logical_cpus": os.cpu_count(),
        "baseline": {"path": str(baseline), "sha256": sha256_file(baseline)},
        "candidate": {"path": str(candidate), "sha256": sha256_file(candidate)},
        "mpirun": mpirun,
        "omp": args.omp,
        "reps": args.reps,
        "cases": args.cases,
        "scf_nmax": args.scf_nmax,
        "energy_tolerance_eV": args.energy_tol,
        "script_sha256": sha256_file(Path(__file__)),
        "pseudopotential_sha256": sha256_file(pseudo_dir / "Si.pz-vbc.UPF"),
    }
    (out_dir / "environment.json").write_text(json.dumps(environment, indent=2))

    results: List[Dict[str, object]] = []
    failed = False

    for case_name in args.cases:
        for omp in args.omp:
            if omp > len(cores):
                print(f"SKIP {case_name} OMP={omp}: only {len(cores)} physical cores available")
                continue
            # Warm-up: one run of each binary, not counted.
            warmups = [
                run_once(baseline, case_name, omp, cores, work_root, pseudo_dir, "warmup-base", mpirun),
                run_once(candidate, case_name, omp, cores, work_root, pseudo_dir, "warmup-cand", mpirun),
            ]
            config_valid = all(r["returncode"] == 0 and r["converged"] for r in warmups)

            base_runs: List[Dict[str, object]] = []
            cand_runs: List[Dict[str, object]] = []
            for rep in range(args.reps):
                order = [("base", baseline), ("cand", candidate)]
                if rep % 2:
                    order.reverse()
                for tag, binary in order:
                    record = run_once(
                        binary,
                        case_name,
                        omp,
                        cores,
                        work_root,
                        pseudo_dir,
                        f"{tag}-r{rep}",
                        mpirun,
                    )
                    if record["returncode"] != 0 or not record["converged"] or record["energy_eV"] is None or not math.isfinite(record["energy_eV"]) or record["veff_pw_seconds"] is None:
                        failed = True
                        config_valid = False
                        print(
                            f"FAILED {case_name} OMP={omp} {tag} r{rep}: rc={record['returncode']} converged={record['converged']}",
                            file=sys.stderr,
                        )
                    (base_runs if tag == "base" else cand_runs).append(record)

            base_wall = [float(r["wall_seconds"]) for r in base_runs]
            cand_wall = [float(r["wall_seconds"]) for r in cand_runs]
            base_veff = [
                float(r["veff_pw_seconds"])
                for r in base_runs
                if r["veff_pw_seconds"] is not None
            ]
            cand_veff = [
                float(r["veff_pw_seconds"])
                for r in cand_runs
                if r["veff_pw_seconds"] is not None
            ]
            paired = [b / c for b, c in zip(base_wall, cand_wall) if c > 0]
            paired_veff = [b / c for b, c in zip(base_veff, cand_veff) if c > 0]

            energies = [r["energy_eV"] for r in base_runs + cand_runs if r["energy_eV"] is not None]
            delta_e = (max(energies) - min(energies)) if energies else float("nan")
            if energies and delta_e > args.energy_tol:
                failed = True
                config_valid = False
                print(
                    f"ENERGY MISMATCH {case_name} OMP={omp}: |ΔE| = {delta_e:.3e} eV",
                    file=sys.stderr,
                )

            failed = failed or not config_valid
            summary = {
                "case": case_name,
                "valid": config_valid,
                "omp": omp,
                "reps": args.reps,
                "baseline_wall_median_s": round(median(base_wall), 4),
                "candidate_wall_median_s": round(median(cand_wall), 4),
                "wall_speedup_median_paired": round(median(paired), 4) if paired and config_valid else None,
                "baseline_veff_pw_median_s": round(median(base_veff), 4) if base_veff else None,
                "candidate_veff_pw_median_s": round(median(cand_veff), 4) if cand_veff else None,
                "veff_pw_speedup_median_paired": round(median(paired_veff), 4) if paired_veff and config_valid else None,
                "energy_eV": round(median(energies), 10) if energies else None,
                "abs_delta_energy_eV": delta_e,
                "baseline_wall_runs_s": base_wall,
                "candidate_wall_runs_s": cand_wall,
            }
            results.append(summary)
            print(
                f"{case_name:14s} OMP={omp}: base {summary['baseline_wall_median_s']:.3f}s "
                f"cand {summary['candidate_wall_median_s']:.3f}s "
                f"speedup {summary['wall_speedup_median_paired']} "
                f"veff {summary['veff_pw_speedup_median_paired']} "
                f"|ΔE|={delta_e:.2e} eV"
            )

    (out_dir / "summary.json").write_text(
        json.dumps({"environment": environment, "passed": not failed, "results": results}, indent=2)
    )

    lines = [
        "# ABACUS CPU PW benchmark",
        "",
        f"Baseline: `{baseline}` (sha256 `{environment['baseline']['sha256'][:12]}…`)",
        f"Candidate: `{candidate}` (sha256 `{environment['candidate']['sha256'][:12]}…`)",
        "",
        "| case | OMP | baseline median (s) | candidate median (s) | wall speed-up | veff_pw speed-up | energy error (eV) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in results:
        lines.append(
            f"| {row['case']} | {row['omp']} | {row['baseline_wall_median_s']:.3f} | "
            f"{row['candidate_wall_median_s']:.3f} | {row['wall_speedup_median_paired']} | "
            f"{row['veff_pw_speedup_median_paired']} | {row['abs_delta_energy_eV']:.2e} |"
        )
    (out_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {out_dir / 'summary.md'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
