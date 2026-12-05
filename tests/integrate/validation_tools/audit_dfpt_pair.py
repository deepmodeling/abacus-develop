"""Autotest post-pair helper: compare this run's raw matrices and polar tensors.

Only compare pairs for which both cases were selected in this invocation.
Autotest calls this after all workers finish, so parallel scheduling is safe.
No frozen output or a previous run's unselected partner is used.
"""

import argparse
import json
from pathlib import Path

from compare_dfpt_dyn import compare, compare_tensors, read_dyn, read_tensors, validate_log


def audit(manifest_path, selected_cases):
    manifest_path = Path(manifest_path)
    config = json.loads(manifest_path.read_text(encoding="utf-8"))
    left = manifest_path.parent
    partner = config["partner"]
    if Path(partner).name != partner:
        raise ValueError("partner must be a sibling Autotest case name")
    if left.name not in selected_cases or partner not in selected_cases:
        return {"skipped": True, "reason": "both paired cases must be selected"}
    right = left.parent / partner
    dyn_path = Path(config["dyn"])
    if dyn_path.is_absolute() or ".." in dyn_path.parts:
        raise ValueError("dyn must name an output inside the case")
    a, b = left / dyn_path, right / dyn_path
    validate_log(left / "log.txt", a.parent / "warning.log")
    validate_log(right / "log.txt", b.parent / "warning.log")
    matrix = compare(read_dyn(a), read_dyn(b), config["atol"], config["rtol"])
    result = {"left": left.name, "right": partner, "matrix": matrix, "passed": matrix["passed"]}
    if config.get("tensors", False):
        tensors = compare_tensors(read_tensors(a), read_tensors(b),
                                  config["tensor_atol"], config["tensor_rtol"])
        result["tensors"] = tensors
        result["passed"] = result["passed"] and tensors["passed"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest")
    parser.add_argument("--selected-cases", required=True)
    args = parser.parse_args()
    try:
        result = audit(args.manifest, args.selected_cases.split())
    except (ValueError, KeyError, IndexError, OSError) as error:
        parser.exit(2, f"DFPT pair audit failed: {error}\n")
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result.get("skipped") or result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
