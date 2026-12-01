"""Verify archived evidence or replay the graph admission study in a new directory."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parent
ADMISSION = ROOT / "admission"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_record(path):
    payload = path.read_bytes()
    if path.suffix == ".gz":
        payload = gzip.decompress(payload)
    return json.loads(payload)


def check_integrity():
    manifest = ROOT.parent / "SHA256SUMS"
    manifest_root = ROOT.parent
    entries = manifest.read_text(encoding="utf8").splitlines()
    seen = set()
    for line in entries:
        expected, name = line.split("  ", 1)
        path = (manifest_root / name).resolve()
        if manifest_root not in path.parents or path in seen or digest(path) != expected:
            raise ValueError(f"Manifest entry failed: {name}")
        seen.add(path)
    frozen = json_record(ADMISSION / "results.json.gz")
    for name, data in frozen["sources"].items():
        if digest(ADMISSION / "inputs" / name) != data["sha256"]:
            raise ValueError(f"Input differs: {name}")
    if len(frozen["sources"]) != 4:
        raise ValueError("Expected four original matrices")
    return len(entries)


def compare(record, reference, skip):
    new = {k: v for k, v in record.items() if k not in skip}
    old = {k: v for k, v in reference.items() if k not in skip}
    if new != old:
        raise ValueError("Replay differs from frozen evidence in " +
                         ", ".join(sorted(k for k in new.keys() | old.keys() if new.get(k) != old.get(k))))


def launch(script, dest):
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = "1"
    subprocess.run([sys.executable, "-E", "-B", str(script), str(dest)],
                   cwd=script.parent, env=env, check=True)


def replay(output, full, manifest_count):
    output = output.resolve()
    if output == ROOT or ROOT in output.parents:
        raise ValueError("Choose an output directory outside the frozen artifact")
    output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="row-admission-") as tmp:
        work = Path(tmp)
        panel = work / "admission"
        panel.mkdir()
        shutil.copy2(ROOT / "study.py", work / "study.py")
        for file in ADMISSION.glob("*.py"):
            shutil.copy2(file, panel / file.name)
        for file in ("protocol.md", "large_protocol.md"):
            shutil.copy2(ADMISSION / file, panel / file)
        shutil.copytree(ADMISSION / "inputs", panel / "inputs")
        if full:
            primary = output / "results.json.gz"
            launch(panel / "study_counter.py", primary)
            compare(json_record(primary), json_record(ADMISSION / primary.name),
                    {"utc", "seconds", "python"})
        else:
            primary = ADMISSION / "results.json.gz"
        shutil.copy2(primary, panel / primary.name)
        launch(panel / "audit.py", output / "audit.json")
        launch(panel / "online.py", output / "online.json")
        audit = json_record(output / "audit.json")
        online = json_record(output / "online.json")
        if audit["results_sha256"] != digest(primary) or online["inputs_sha256"] != digest(primary):
            raise ValueError("Replay did not consume the selected primary record")
        expected_audit = json_record(ADMISSION / "audit.json")
        # Windows and POSIX paths order upper-case archive names differently.
        # Each panel has a unique key and its entire scientific record is kept.
        for record in (audit, expected_audit):
            record["primary"].sort(key=lambda item: (item["graph"], item["index"]))
        compare(audit, expected_audit, {"utc", "results_sha256"})
        compare(online, json_record(ADMISSION / "online.json"), {"seconds", "inputs_sha256"})
        if full:
            large = output / "large.json.gz"
            launch(panel / "large.py", large)
            compare(json_record(large), json_record(ADMISSION / large.name), {"utc"})
    report = dict(mode="replay" if full else "audit", verified_manifest_entries=manifest_count,
                  primary_file_sha256=digest(primary), cells=audit["cells"],
                  mask_decisions=audit["masks"], primary_panels=online["cells"],
                  incremental_attempts=online["admission_transitions"],
                  hunter_decisions=online["hunter_decisions"], hunter_false_denials=online["hunter_false_denials"],
                  scientific_fields_match=True, elapsed_seconds=round(time.monotonic() - started, 4),
                  python=platform.python_version(), system=platform.system(),
                  platform_machine=platform.machine())
    if full:
        import numpy
        import scipy
        report.update(restriction_panels=sum(map(len, json_record(output / "large.json.gz")["sources"].values())),
                      numpy=numpy.__version__, scipy=scipy.__version__)
    (output / "receipt.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(json.dumps(report, ensure_ascii=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode")
    modes.add_parser("check", help="Hash the immutable files and the four original inputs (default)")
    for mode, desc in (("audit", "Audit the frozen certificates and online API using standard Python"),
                       ("replay", "Recompile from the matrices, compare the result, run both audits and the 64-row stage")):
        item = modes.add_parser(mode, help=desc)
        item.add_argument("output", type=Path, help="New directory outside the artifact")
    args = parser.parse_args()
    n = check_integrity()
    if args.mode in (None, "check"):
        print(f"{n} archive files and four source digests verified.")
    else:
        replay(args.output, args.mode == "replay", n)


if __name__ == "__main__":
    main()
