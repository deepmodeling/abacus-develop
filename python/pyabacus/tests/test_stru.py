"""STRU round-trips for the external local-RI auxiliary basis."""
from pathlib import Path

import pytest

from pyabacus.io.stru import read_stru, write_stru


WATER = Path(__file__).resolve().parents[3] / "tests/08_RI/lr_tddft_lda_s1_gamma/STRU"


def test_auxiliary_orbital_paths_roundtrip(tmp_path):
    src = tmp_path / "STRU"
    src.write_text(WATER.read_text().replace("H_ONCV", "../H_ONCV") + "\nABFS_ORBITAL\n./basis/H.abf  # hydrogen\n/opt/basis/O.abf\n")
    geometry = read_stru(src)
    assert geometry["species"][0]["pp_file"].startswith("../H_ONCV")
    assert [s["abfs_file"] for s in geometry["species"]] == ["./basis/H.abf", "/opt/basis/O.abf"]
    write_stru(tmp_path, geometry, "copy")
    assert read_stru(tmp_path / "copy") == geometry


def test_missing_auxiliary_orbital(tmp_path):
    src = tmp_path / "STRU"
    src.write_text(WATER.read_text() + "\nABFS_ORBITAL\nbasis/H.abf\n")
    with pytest.raises(ValueError, match="ABFS_ORBITAL"):
        read_stru(src)
