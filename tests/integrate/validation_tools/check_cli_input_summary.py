"""Check command-line input handling with the zero-step relaxation fixture."""

import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def check_cli_input_summary(binary, fixture, work):
    shutil.copyfile(fixture / "STRU", work / "STRU")
    shutil.copyfile(fixture / "INPUT", work / "INPUT.alt")
    summary = work / "OUT.autotest" / "INPUT.info"
    for option in ("--input", "-in"):
        subprocess.run([binary, option, "INPUT.alt"], cwd=work, check=True)
        if not re.search(r"^relax_nmax\s+0\b", summary.read_text(), re.MULTILINE):
            raise AssertionError("INPUT.info does not contain the selected dry-run settings")
        if option == "--input":
            summary.write_text("stale summary\n")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check_cli_input_summary(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(directory))
