"""Coverage receipts for the experimental Linux plant benchmark."""
import csv
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

PROCESSED = "PROCESSED"
UNKNOWN = "UNASSESSABLE_SINGLE_TIP"
SHARD = "HGT_tree_assessment.case.json"
GLOBAL = "HGT_tree_assessment.global.json"


def digest(path):
    with Path(path).open("rb") as src:
        value = hashlib.sha256()
        for chunk in iter(lambda: src.read(1 << 20), b""):
            value.update(chunk)
        return value.hexdigest()


def publish(path, document):
    path = Path(path)
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as out:
        tmp = out.name
        try:
            json.dump(document, out, ensure_ascii=False, sort_keys=True)
            out.write("\n")
            out.flush()
            os.fsync(out.fileno())
        except BaseException:
            os.unlink(tmp)
            raise
    os.replace(tmp, path)


def names(directory):
    return {p.name for p in Path(directory).iterdir() if not p.name.startswith(".")
            and p.name.endswith(("tree", "tre", "treefile")) and p.is_file()}


def group(directory, receipts, donors):
    directory = Path(directory).absolute()
    expected = names(directory)
    if set(receipts) != set(donors) or (expected and not donors):
        raise ValueError("Incomplete donor coverage for " + str(directory))
    consensus = None
    hashes = {}
    for donor, path in receipts.items():
        rows = {}
        with Path(path).open() as src:
            reader = csv.DictReader(src, delimiter="\t")
            if reader.fieldnames != ["TreeFile", "Donor", "Assessment"]:
                raise ValueError("Invalid assessment header in " + str(path))
            for row in reader:
                file = Path(row["TreeFile"]).absolute()
                state = row["Assessment"]
                if (file.parent != directory or row["Donor"] != donor
                        or state not in (PROCESSED, UNKNOWN) or file.name in rows):
                    raise ValueError("Invalid native assessment row in " + str(path))
                rows[file.name] = state
        if rows.keys() != expected or (consensus is not None and rows != consensus):
            raise ValueError("Native input/receipt disagreement in " + str(path))
        consensus = rows
        hashes[Path(path).name] = digest(path)
    return {"states": consensus or {}, "receipts": hashes}


def combine(parts):
    states, receipts = {}, {}
    for part in parts:
        for name, state in part["states"].items():
            if name in states:
                raise ValueError("Duplicate input tree across partitions: " + name)
            states[name] = state
        for name, sha in part["receipts"].items():
            if name in receipts:
                raise ValueError("Duplicate native donor receipt: " + name)
            receipts[name] = sha
    return {"states": states, "receipts": receipts}


def write_case(directory, parts):
    directory = Path(directory)
    rec = combine(parts)
    if rec["states"].keys() != names(directory):
        raise ValueError("Recipient routing lost input trees in " + str(directory))
    publish(directory.parent / SHARD, rec)


def verified_case(work):
    source = work / SHARD
    data = json.loads(source.read_text())
    states = data["states"]
    if states.keys() != names(work / "treedir"):
        raise ValueError("Input manifest changed in " + str(work))
    covered, group_inputs = set(), {}
    for name, expected_sha in data["receipts"].items():
        path = work / name
        if Path(name).name != name or digest(path) != expected_sha:
            raise ValueError("Missing or modified native donor receipt: " + str(path))
        tree_directory, separator, policy = name.partition(".From")
        donor, cut, _ = policy.partition("_Cut")
        if not separator or not cut or not donor:
            raise ValueError("Unrecognized native donor receipt: " + str(path))
        seen = set()
        with path.open() as src:
            reader = csv.DictReader(src, delimiter="\t")
            if reader.fieldnames != ["TreeFile", "Donor", "Assessment"]:
                raise ValueError("Invalid header: " + str(path))
            for row in reader:
                tree = Path(row["TreeFile"])
                state = row["Assessment"]
                if (tree.parent.name != tree_directory or row["Donor"] != donor
                        or state not in (PROCESSED, UNKNOWN) or state != states.get(tree.name)
                        or tree.name in seen):
                    raise ValueError("Native row and case receipt disagree: " + str(path))
                seen.add(tree.name)
        if tree_directory in group_inputs and group_inputs[tree_directory] != seen:
            raise ValueError("Inconsistent donor inputs in " + str(work))
        group_inputs[tree_directory] = seen
    for seen in group_inputs.values():
        if covered.intersection(seen):
            raise ValueError("Duplicate input across recipient groups in " + str(work))
        covered.update(seen)
    if covered != set(states):
        raise ValueError("Unreceipted input in " + str(work))
    return states, digest(source)


def collect_cases(root, cases):
    states, case_hashes = {}, {}
    for label, work in cases:
        case_states, case_hashes[label] = verified_case(work)
        overlap = states.keys() & case_states.keys()
        if overlap:
            disagree = [k for k in overlap if states[k] != case_states[k]]
            if disagree:
                raise ValueError("Duplicate tree disagrees across cases at " + str(work))
        states.update(case_states)
    if not case_hashes:
        raise ValueError("No complete benchmark cases")
    rec = {"states": states, "cases": case_hashes}
    publish(root / GLOBAL, rec)
    return rec


def collate(root, shardbase, case_ids):
    root, shardbase = Path(root), Path(shardbase)
    cases = [("case%d" % cid, shardbase / ("case%d" % cid)) for cid in case_ids]
    return collect_cases(root, cases)


def verify_layout(root, expected_cases):
    if expected_cases < 0:
        raise ValueError("Expected a nonnegative case count")
    if expected_cases == 0:
        if (root / ".step3_shards").exists() or (root / ".shard_work").exists():
            raise ValueError("A sharded run must declare its full planned case count")
        return collect_cases(root, [("unsharded", root)])
    shardbase = root / ".step3_shards"
    cases = range(1, expected_cases + 1)
    extra = {p.name for p in shardbase.iterdir() if p.is_dir() and p.name.startswith("case")
             and p.name[4:].isdigit()} - {"case%d" % n for n in cases}
    if extra:
        raise ValueError("Unexpected cases outside the pinned run layout: " + str(sorted(extra)))
    return collate(root, shardbase, cases)
