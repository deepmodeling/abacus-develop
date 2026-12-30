"""Regression tests for energy tables in the PyABACUS subprocess driver."""

from __future__ import annotations

from pathlib import Path
from subprocess import CompletedProcess
from unittest.mock import patch

import pytest

import pyabacus
from pyabacus.driver import runner


def test_subprocess_uses_last_table(tmp_path, monkeypatch):
    (tmp_path / "INPUT").write_text("INPUT_PARAMETERS\nsuffix Si\n")
    monkeypatch.setattr(runner, "_find_abacus_executable", lambda: "abacus")

    # First and last rows from the Si2 PW example with out_freq_elec 1.
    def run_abacus(cmd, *, cwd, **_kwargs):
        output = Path(cwd) / "OUT.Si"
        output.mkdir()
        (output / "running_scf.log").write_text(
            " --> #ION MOVE# 1  #ELEC ITER# 1\n"
            " E_KohnSham -15.8356040156 -215.4544458837\n"
            " E_band 0.4041899412 5.4992862748\n"
            " E_Fermi 0.4525327938 6.1570245276\n"
            " E_gap(k) 0.0777930764 1.0584291045\n"
            " --> #ION MOVE# 1  #ELEC ITER# 5\n"
            " E_KohnSham -15.8393710068 -215.5056984286\n"
            " E_band 0.6946875711 9.4517092972\n"
            " E_Fermi 0.4814734492 6.5507823445\n"
            " E_gap(k) 0.0441315906 0.6004410940\n"
            " #SCF IS CONVERGED#\n"
            " !FINAL_ETOT_IS -215.5056984286051 eV\n"
        )
        return CompletedProcess(cmd, 0)

    monkeypatch.setattr(runner.subprocess, "run", run_abacus)
    with patch.dict("sys.modules", {"pyabacus.driver._driver_pack": None}):
        result = pyabacus.abacus(str(tmp_path), calculate_force=False)

    assert result.converged
    assert result.niter == 5
    assert result.etot == -215.5056984286051
    assert result.eband == 9.4517092972
    assert result.fermi_energy == 6.5507823445
    assert result.bandgap == 0.6004410940


def test_legacy_energy_components_and_total_fallback(tmp_path):
    log = tmp_path / "running_scf.log"
    log.write_text(
        " LCAO ALGORITHM --- ION= 1 ELEC= 1---\n"
        " E_KohnSham -1 -13.6\n E_Hartree 1 13.6\n E_xc -1 -13.6\n"
        " E_Ewald -1 -13.6\n E_entropy(-TS) 0 0\n E_exx 0 0\n"
        " LCAO ALGORITHM --- ION= 1 ELEC= 2---\n"
        " E_KohnSham -2 -27.2\n E_Hartree +2 +27.2\n E_xc -0.5 -6.8\n"
        " E_Ewald -3 -40.8\n E_entropy(-TS) -0.01 -1.36e-1\n E_exx -2 -27.2\n"
    )
    result = runner._parse_running_log(str(log))
    assert result.etot == -27.2
    assert result.hartree_energy == 27.2
    assert result.etxc == -6.8
    assert result.ewald_energy == -40.8
    assert result.demet == -0.136
    assert result.exx == -27.2


def test_missing_scalar_rows_do_not_reuse_previous_values(tmp_path):
    log = tmp_path / "running_scf.log"
    log.write_text(
        " E_KohnSham -1 -13.6\n E_band 2 27.2\n"
        " E_Fermi 1 13.6\n E_gap(k) 0.1 1.36\n"
        " !FINAL_ETOT_IS -13.6000000001 eV\n"
        " E_KohnSham -2 -27.2\n"
        " E_Fermi = 4.4\n"
        " E_Fermi_up 2 27.2\n E_Fermi_dw 3 40.8\n"
        " E_gap_up(k) 0.2 2.72\n E_gap_dw(k) 0.3 4.08\n"
    )
    result = runner._parse_running_log(str(log))
    assert result.etot == -27.2
    assert result.eband == result.fermi_energy == result.bandgap == 0.0


@pytest.mark.parametrize("marker", ["#ELEC ITER# 2", "ION= 1 ELEC= 2---"])
def test_unfinished_iteration_discards_earlier_table(tmp_path, marker):
    log = tmp_path / "running_scf.log"
    log.write_text(f" E_KohnSham -1 -13.6\n E_Fermi 1 13.6\n {marker}\n")
    result = runner._parse_running_log(str(log))
    assert result.etot == result.fermi_energy == 0.0
