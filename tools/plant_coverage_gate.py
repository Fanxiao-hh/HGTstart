"""Experimental coverage report. A trusted, independently pinned roster retains all units."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.native_assessability import verify_layout, digest, PROCESSED, UNKNOWN


def inspect(work, case_count, roster, expected_sha):
    if case_count < 0 or digest(roster) != expected_sha:
        raise ValueError("Invalid case count or changed frozen denominator roster")
    rec = verify_layout(work, case_count)
    denominators, pending, identifiers = Counter(), {}, set()
    with roster.open() as src:
        reader = csv.DictReader(src, delimiter="\t")
        if reader.fieldnames != ["Unit", "Role", "TreeFile"]:
            raise ValueError("Invalid frozen roster format")
        for row in reader:
            unit, role, tree = (row[k] for k in reader.fieldnames)
            if not unit or unit in identifiers or role not in {"POSITIVE", "NEGATIVE", "CORE"}:
                raise ValueError("Invalid or duplicate benchmark unit")
            identifiers.add(unit)
            denominators[role] += 1
            status = rec["states"].get(tree, "NO_MATCHED_TREE_RECEIPT")
            if status != PROCESSED:
                pending[unit] = {"role": role, "assessment": status}
    if not identifiers:
        raise ValueError("Empty frozen roster")
    return {"candidate_only": True, "official_ranking_eligible": False,
            "roster_sha256": expected_sha, "denominators": dict(denominators),
            "unassessed_roster_units": pending,
            "unassessable_trees": sorted(t for t, s in rec["states"].items() if s == UNKNOWN),
            "all_roster_units_have_processed_tree": not bool(pending)}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("case_count", type=int, help="Positive planned shard count, or 0 for a planned unsharded run")
    p.add_argument("roster", type=Path)
    p.add_argument("roster_sha256")
    args = p.parse_args()
    result = inspect(args.work, args.case_count, args.roster, args.roster_sha256)
    print(json.dumps(result, indent=2, sort_keys=True))
    # A prerelease coverage report never authorizes publication of a ranking.
    sys.exit(2)
