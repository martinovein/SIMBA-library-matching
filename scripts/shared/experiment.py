"""Experiment resolution, checkpoint lifecycle and Windows process orchestration."""
import argparse
import hashlib
import json
import logging
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from itertools import islice
from pathlib import Path

import count_nnk_fastq as nnk
from . import counting, reporting
from .fastq_io import discover, records
from .reference import load_classic


def parse(design, argv):
    parser = argparse.ArgumentParser(description=f"Strict SIMBA {design} counting")
    parser.set_defaults(library_type=design, max_n=0)
    parser.add_argument("--experiment-dir", type=Path, required=design == "classic")
    parser.add_argument("--workbook", type=Path)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--data-dir", type=Path)
    source.add_argument("--archive", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--threads", type=int)
    parser.add_argument("--min-base-quality", type=int, default=20)
    parser.add_argument("--min-mean-quality", type=float)
    parser.add_argument("--anchor5")
    parser.add_argument("--anchor3")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--max-reads-per-file", type=int)
    parser.add_argument("--unexpected-top-n", type=int, default=100)
    parser.add_argument("--verbose", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--resume", action="store_true")
    mode.add_argument("--force", action="store_true")
    if design == "NNK":
        parser.add_argument("--max-n", type=int, default=0)
        parser.add_argument("--qc-min-mapping-rate", type=float, default=.5)
        parser.add_argument("--qc-min-replicate-corr", type=float, default=.7)
    args = parser.parse_args(argv)
    if args.threads is None:
        args.threads = 8 if args.experiment_dir else 1
    if not 1 <= args.threads <= 61 or (args.max_reads_per_file is not None and args.max_reads_per_file < 1):
        parser.error("Use 1–61 workers and a positive read limit")
    if args.unexpected_top_n < 0 or args.max_n < 0 or not 0 <= args.min_base_quality <= 93 or (
            args.min_mean_quality is not None and not 0 <= args.min_mean_quality <= 93):
        parser.error("Invalid reporting or Phred threshold")
    return args


def resolve(args):
    design = args.library_type
    folder = args.experiment_dir
    if folder:
        folder = folder.resolve()
        if not folder.is_dir() or folder.parent.name != design:
            raise ValueError(f"Expected an experiment directory under {design}/")
        experiment = folder.name
        books = [args.workbook] if args.workbook else [
            p for p in folder.glob("*.xlsx") if not p.name.startswith("~$")]
        if len(books) != 1:
            raise ValueError("Expected exactly one workbook, specify --workbook")
        workbook = books[0]
        default = Path(design) / experiment
    else:
        workbook = args.workbook or Path("library-description.xlsx")
        if not args.archive and not args.data_dir:
            args.data_dir = Path("data")
        experiment = "nnk_counting"
        default = Path(experiment)
    sources = discover(folder, args.archive, args.data_dir)
    out = args.output_dir or Path("outputs") / default
    if args.max_reads_per_file:
        out = (args.output_dir / "validation" if args.output_dir else Path("outputs/validation") / default)
        out /= f"first-{args.max_reads_per_file}"
    dest = out.resolve()
    for path in [workbook, *(s.path for s in sources.values())]:
        if path.resolve().is_relative_to(dest):
            raise ValueError("Output directory contains an input")
    for root in (folder, args.data_dir):
        if root and dest.is_relative_to(root.resolve()):
            raise ValueError("Keep outputs outside input directories")
    return experiment, workbook, sources, out


def prepare(args, workbook, sources):
    if args.library_type == "classic":
        bundle = load_classic(workbook, args.anchor5, args.anchor3)
        samples = [nnk.Sample(name, src.condition, "", "", None, False, i)
                   for i, (name, src) in enumerate(sources.items())]
    else:
        bundle = nnk.validate_and_expand(workbook, args.data_dir, args.anchor5, args.anchor3, sources)
        if bundle.fatal_messages:
            raise ValueError("\n".join(bundle.fatal_messages))
        samples = bundle.samples
        if set(sources) != {s.fastq_filename for s in samples}:
            raise ValueError("Unexpected FASTQ files absent from Samples")
        for keys in (bundle.parents, [s.sample_id for s in samples]):
            if len(set(k.casefold() for k in keys)) != len(keys):
                raise ValueError("Duplicate parent or sample ID")
            for key in keys:
                if not key or key in (".", "..") or any(c in key for c in '/\\:*?"<>|') or key.endswith((" ", ".")):
                    raise ValueError(f"Unsafe Enrich2 path component: {key!r}")
    for anchor in (bundle.anchor5, bundle.anchor3):
        if len(anchor) < 12 or set(anchor) - nnk.DNA_BASES:
            raise ValueError("Expected ACGT anchors of at least 12 bases")
    for warning in bundle.warnings:
        logging.warning("%s", warning)
    return bundle, samples


def probe(sources, bundle, limit):
    """Check each file prefix without assuming that every condition has hits."""
    good = 0
    for source in sources.values():
        hits = 0
        try:
            count = 0
            for count, _, seq, _, qual, error in islice(records(source), min(100, limit or 100)):
                if error:
                    raise ValueError(error)
                ext = nnk.extract_read(seq, qual, bundle.anchor5, bundle.anchor3)
                if ext and not ext.reason and len(ext.coding) in bundle.expected_lengths:
                    hits += 1
        except Exception as exc:
            raise ValueError(f"{source.filename}: {exc}") from exc
        if not count:
            raise ValueError(f"{source.filename}: empty FASTQ")
        if not hits:
            logging.warning("%s: no expected-length extraction in prefix", source.filename)
        good += hits
    if not good:
        raise ValueError("No compatible insert in sampled prefixes. Check --anchor5 and --anchor3")
    return good


def utc():
    return datetime.now(timezone.utc).isoformat()


def dump(path, obj):
    nnk.atomic_write_text(path, json.dumps(obj, indent=2, sort_keys=True) + "\n")


def git_version():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=Path(__file__).parent,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def execute(args):
    started = time.perf_counter()
    experiment, workbook, sources, out = resolve(args)
    bundle, samples = prepare(args, workbook, sources)
    settings = dict(library_type=args.library_type, experiment=experiment,
                    pipeline_version=nnk.PIPELINE_VERSION,
                    reference_expansion_version=nnk.REFERENCE_EXPANSION_VERSION,
                    workbook_sha256=nnk.sha256_file(workbook), anchor5=bundle.anchor5,
                    anchor3=bundle.anchor3, expected_lengths=bundle.expected_lengths,
                    orientation="both_exact", phred_offset=33, max_n=args.max_n,
                    min_base_quality=args.min_base_quality, min_mean_quality=args.min_mean_quality,
                    max_reads_per_file=args.max_reads_per_file, unexpected_top_n=args.unexpected_top_n,
                    inputs={k: v.identity() for k, v in sources.items()})
    mode = "validation" if args.max_reads_per_file else "production"
    params = dict(settings, mode=mode, threads=args.threads, workbook=workbook.name,
                  git_commit=git_version(), start_utc=utc(), warnings=bundle.warnings,
                  reference_count=len(bundle.seq_to_variant), conditions=len(samples))
    if args.library_type == "NNK":
        params.update(qc_min_mapping_rate=args.qc_min_mapping_rate,
                      qc_min_replicate_corr=args.qc_min_replicate_corr, controls=len(bundle.controls))
    if args.dry_run:
        print(json.dumps({k: v for k, v in params.items() if k != "inputs"}, indent=2))
        print(f"Output {out}, compatible sampled inserts {probe(sources, bundle, args.max_reads_per_file)}")
        return 0
    signature = hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()
    params["signature"] = signature
    manifest = out / "run_parameters.json"
    if out.exists() and any(out.iterdir()):
        if not (args.resume or args.force):
            raise ValueError(f"{out} exists. Choose --resume, --force or a fresh --output-dir")
        if not manifest.is_file():
            raise ValueError("Refusing to overwrite an unmanaged directory")
        previous = json.loads(manifest.read_text())
        if previous.get("mode") != mode or not previous.get("signature"):
            raise ValueError("Use a new directory for this run type")
        if previous.get("library_type") != args.library_type or previous.get("experiment") != experiment:
            raise ValueError("This output belongs to another experiment")
        if args.resume and previous["signature"] != signature:
            changed = [k for k, v in settings.items() if previous.get(k) != v]
            raise ValueError(f"Incompatible checkpoints. Changed {changed}")
        if args.force:
            # Preserve the entire previous directory, including any unrelated files.
            backup = out.with_name(out.name + ".previous-" + str(time.time_ns()))
            out.rename(backup)
            logging.warning("Previous run preserved in %s", backup)
    out.mkdir(parents=True, exist_ok=True)
    checkpoints = out / "checkpoints"
    checkpoints.mkdir(exist_ok=True)
    handler = logging.FileHandler(out / ("run.log" if args.library_type == "classic" else "pipeline.log"),
                                  encoding="utf-8")
    logging.getLogger().addHandler(handler)
    summary = dict(mode=mode, status="running", start_utc=params["start_utc"], signature=signature,
                   successful_conditions=0, failed_conditions=0, failures={}, reused_conditions=0)
    try:
        dump(manifest, params)
        dump(out / "run_summary.json", summary)
        config = dict(settings, seq_to_variant=bundle.seq_to_variant,
                      seq_to_control=getattr(bundle, "seq_to_control", {}))
        config.pop("inputs")
        paths = {}
        tasks = []
        for sample in samples:
            src = sources[sample.fastq_filename]
            cp = checkpoints / (hashlib.sha256(src.filename.encode()).hexdigest() + ".json")
            paths[src.condition] = cp
            if args.resume and cp.exists():
                cached = json.loads(cp.read_text(encoding="utf-8"))
                if cached.get("signature") != signature or cached.get("condition") != src.condition:
                    raise ValueError(f"Incompatible checkpoint {src.filename}")
                summary["reused_conditions"] += 1
                summary["successful_conditions"] += 1
                logging.info("Reused %s", src.condition)
            else:
                tasks.append((src, sample))
        if tasks:
            process(tasks, config, paths, summary, min(args.threads, len(tasks)))
        if summary["failures"]:
            summary["status"] = "failed"
            reporting.failures(out, params, sources, summary)
            return 1
        def results():
            for path in paths.values():
                yield json.loads(path.read_text(encoding="utf-8"))
        if args.library_type == "classic":
            summary.update(reporting.classic(out, params, bundle, results))
        else:
            summary.update(nnk.count_outputs(bundle, list(results()), out, params))
        summary["status"] = "validation_complete" if args.max_reads_per_file else "complete"
        logging.info("%s: %s", summary["status"], out)
        return 0
    except BaseException as exc:
        summary.update(status="interrupted" if isinstance(exc, KeyboardInterrupt) else "failed", error=str(exc))
        raise
    finally:
        summary.update(end_utc=utc(), duration_seconds=time.perf_counter() - started)
        logging.getLogger().removeHandler(handler)
        handler.close()
        dump(out / "run_summary.json", summary)


def process(tasks, config, paths, summary, workers):
    def accept(task, get_result):
        src = task[0]
        try:
            result = get_result()
            if result["malformed_messages"]:
                raise ValueError(result["malformed_messages"][0])
            result["signature"] = summary["signature"]
            dump(paths[src.condition], result)
            summary["successful_conditions"] += 1
            logging.info("[%d/%d] %s: %d reads in %.2fs", summary["successful_conditions"],
                         len(paths), src.condition, result["total_reads"], result["seconds"])
        except Exception as exc:
            logging.error("%s: %s", src.filename, exc)
            summary["failures"][src.condition] = str(exc)
            summary["failed_conditions"] += 1

    if workers == 1:
        for task in tasks:
            accept(task, lambda: counting.count(*task, config))
    else:
        with ProcessPoolExecutor(workers, initializer=counting.initialize, initargs=(config,)) as pool:
            futures = {pool.submit(counting.worker, task): task for task in tasks}
            for future in as_completed(futures):
                accept(futures.pop(future), future.result)


def run(args):
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    try:
        return execute(args)
    except KeyboardInterrupt:
        logging.error("Interrupted. Use --resume to recover completed conditions")
        return 130
    except Exception as exc:
        logging.error("%s", exc, exc_info=args.verbose)
        return 1
