"""Experimental QC of completed classic count exports, without sequencing inputs."""

import argparse
import json
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import matplotlib

matplotlib.use("Agg")
import numpy
import pandas
import scipy
from qc.agreement import references, replicates
from qc.controls import controls
from qc.core import Study, digest, require
from qc.report import SECTIONS, Report
from qc.similarity import similarity
from qc.synonyms import synonyms

VERSION = "0.4.0"
FILES = [
    "condition_qc.csv",
    "reference_library.csv",
    "peptide_counts.csv",
    "dna_counts.csv",
    "run_parameters.json",
    "run_summary.json",
]


def peak_mib():
    if sys.platform == "win32":
        import ctypes as c

        kernel = c.windll.kernel32
        kernel.GetCurrentProcess.restype = c.c_void_p
        memory = (c.c_size_t * 10)()
        if c.windll.psapi.GetProcessMemoryInfo(
            c.c_void_p(kernel.GetCurrentProcess()), memory, c.sizeof(memory)
        ):
            return memory[1] / 2**20
        return None
    import resource

    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        2**20 if sys.platform == "darwin" else 1024
    )


def run(argv=None):
    start = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    for k in ("input-dir", "output-dir", "config"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--min-t0", type=int, default=10)
    parser.add_argument("--min-dna-t0", type=int, default=10)
    parser.add_argument("--pseudocount", type=float, default=0.5)
    parser.add_argument("--skip", choices=list(SECTIONS), action="append", default=[])
    args = parser.parse_args(argv)
    path, out = args.input_dir.resolve(), args.output_dir.resolve()
    archive = out.with_name(out.name + "-review.zip")
    require(
        not out.is_relative_to(path) and not out.exists() and not archive.exists(),
        "Use a fresh output directory and ZIP outside production",
    )
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=Path(__file__).parent,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = None
    params = {
        "version": VERSION,
        "git": commit,
        "config": config,
        "started": datetime.now(timezone.utc).isoformat(),
        "arguments": vars(args),
        "python": platform.python_version(),
        "packages": {m.__name__: m.__version__ for m in (numpy, pandas, scipy, matplotlib)},
    }

    def fingerprints():
        return {k: digest(path / k) for k in FILES}

    params["sha256"] = fingerprints()
    s = Study(path, config, args.pseudocount, args.min_t0, args.min_dna_t0)
    require(
        "references" in args.skip or not s.refs or len(set(s.refs)) == len(s.refs) == 2,
        "Select two independent reference constructs or skip references",
    )
    out.mkdir(parents=True)
    s.coverage(out)
    report = Report(s, out)
    for fn in (similarity, replicates, references, synonyms, controls):
        if (
            fn.__name__ in args.skip
            or (fn is references and not s.refs)
            or (fn is controls and not s.controls)
        ):
            continue
        print(fn.__name__, flush=True)
        fn(s, report.section(fn.__name__), report)
    report.finish()
    require(fingerprints() == params["sha256"], "Production files changed during QC")
    params.update(
        signature=s.signature,
        sections=list(report.sections),
        seconds_before_zip=time.perf_counter() - start,
        peak_MiB=peak_mib(),
    )
    (out / "run_parameters.json").write_text(
        json.dumps(params, indent=2, default=str), encoding="utf8"
    )
    with ZipFile(archive, "x", compression=ZIP_DEFLATED) as z:
        for item in out.rglob("*"):
            if item.is_file() and item.suffix in {".csv", ".md", ".png", ".svg", ".html", ".json"}:
                z.write(item, item.relative_to(out))
    print(
        archive,
        archive.stat().st_size,
        "bytes",
        round(time.perf_counter() - start, 2),
        "seconds",
        peak_mib(),
        "MiB",
    )


if __name__ == "__main__":
    run()
