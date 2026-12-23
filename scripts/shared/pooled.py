"""Single-pass raw FASTQ reader with bounded parallel batches."""
from collections import Counter, defaultdict, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from itertools import islice
import logging
import json
import sqlite3

import count_nnk_fastq as nnk
from . import counting
from .barcodes import assign
from .fastq_io import records, SUFFIX

BATCH = 10000


def classify(batch, params=None):
    params = params or counting._SETTINGS
    groups = defaultdict(list)
    totals = Counter()
    for seq, qual in batch:
        hit, category = assign(seq.upper(), params["lookup"], params["anchor3"])
        totals[category] += 1
        if hit:
            name, left, right = hit
            groups[name].append((0, "", seq[left:right], "", qual[left:right], None))
    partial = {}
    for name, stream in groups.items():
        result = nnk.SampleResult(None, 0)
        unexpected = counting.Unexpected()
        stats = counting.consume(result, stream, params, unexpected)
        # One batch is smaller than the spill threshold.
        result.unexpected_orientation = {}
        partial[name] = result, stats, unexpected.pending
    if sum(totals.values()) != len(batch):
        raise RuntimeError("Raw assignment accounting mismatch")
    return totals, partial


def batches(src, limit):
    batch = []
    for i, _, seq, _, qual, error in islice(records(src), limit):
        if error:
            raise ValueError(f"{src.filename} record {i}: {error}")
        batch.append((seq, qual))
        if len(batch) == BATCH:
            yield batch
            batch = []
    if batch:
        yield batch


def bounded_map(pool, stream, workers, params):
    pending = deque()
    for batch in stream:
        if not pool:
            yield classify(batch, params)
            continue
        pending.append(pool.submit(classify, batch))
        if len(pending) >= 2 * workers:
            yield pending.popleft().result()
    while pending:
        yield pending.popleft().result()


class Combined:
    def __init__(self, sample, raw):
        self.result = nnk.SampleResult(sample, 0)
        self.by_input = {src.filename: Counter() for src in raw}
        self.unexpected = counting.Unexpected()
        self.hist = Counter()
        self.extra = self.seconds = 0

    def add(self, filename, data):
        part, (hist, extra, seconds), pending = data
        self.by_input[filename].update(part.category_counts)
        self.hist.update(hist)
        self.extra += extra
        self.seconds += seconds
        for key in ("total_reads", "mean_quality_sum", "total_bases", "q20_bases", "q30_bases"):
            setattr(self.result, key, getattr(self.result, key) + getattr(part, key))
        for key in ("category_counts", "orientation_counts", "read_lengths", "dna_counts", "control_counts"):
            getattr(self.result, key).update(getattr(part, key))
        self.unexpected.pending.update(pending)
        if len(self.unexpected.pending) >= 5000:
            self.unexpected.flush()

    def finish(self, limit):
        self.unexpected.collect(self.result, limit)
        return counting.finish(self.result, self.hist, self.extra, self.seconds, self.by_input)


def checkpoint(path, signature, audit, combined):
    """Snapshot cumulative lane counts, including every unexpected sequence."""
    tmp = path.with_suffix(".tmp")
    with sqlite3.connect(tmp) as db:
        db.execute("DROP TABLE IF EXISTS state")
        db.execute("DROP TABLE IF EXISTS hits")
        db.execute("CREATE TABLE state(name TEXT PRIMARY KEY, payload TEXT)")
        db.execute("CREATE TABLE hits(name TEXT, dna TEXT, f INTEGER, r INTEGER)")
        db.execute("INSERT INTO state VALUES (?,?)", ("", json.dumps([signature, audit])))
        for name, group in combined.items():
            state = counting.finish(group.result, group.hist, group.extra, group.seconds, group.by_input)
            db.execute("INSERT INTO state VALUES (?,?)", (name, json.dumps(state)))
            if group.unexpected.db or group.unexpected.pending:
                group.unexpected.flush()
                hits = group.unexpected.db.execute("SELECT dna,f,r FROM hits")
                db.executemany("INSERT INTO hits VALUES (?,?,?,?)", ((name, *r) for r in hits))
    db.close()
    tmp.replace(path)


def restore(path, signature, combined):
    with sqlite3.connect(path) as db:
        stored, audit = json.loads(db.execute("SELECT payload FROM state WHERE name=''").fetchone()[0])
        if signature != stored:
            raise ValueError("Incompatible pooled checkpoint")
        for name, payload in db.execute("SELECT name,payload FROM state WHERE name!=''"):
            data = json.loads(payload)
            group = combined[name]
            group.hist.update({int(k): v for k, v in data["insert_lengths"].items()})
            group.extra, group.seconds = data["external"], data["seconds"]
            group.result.read_lengths.update({int(k): v for k, v in data["read_lengths"].items()})
            for lane, counts in data["by_input"].items():
                group.by_input[lane].update(counts)
            for key in ("category_counts", "orientation_counts", "dna_counts", "control_counts"):
                getattr(group.result, key).update(data[key])
            for key in ("total_reads", "mean_quality_sum", "total_bases", "q20_bases", "q30_bases"):
                setattr(group.result, key, data[key])
        for name, dna, forward, reverse in db.execute("SELECT * FROM hits"):
            unexpected = combined[name].unexpected
            unexpected.pending[dna, "forward"] += forward
            unexpected.pending[dna, "reverse_complement"] += reverse
            if len(unexpected.pending) >= 5000:
                unexpected.flush()
    db.close()
    logging.info("Restored %d completed pooled inputs", len(audit))
    return audit


def process(raw, samples, config, workers, save, checkpoints, signature):
    combined = {s.fastq_filename.removesuffix(SUFFIX): Combined(s, raw) for s in samples}
    audit = {}
    snapshot = checkpoints / "pooled.sqlite"
    try:
        if snapshot.exists():
            audit = restore(snapshot, signature, combined)
        with ExitStack() as stack:
            pool = None
            if workers > 1:
                pool = stack.enter_context(ProcessPoolExecutor(
                    workers, initializer=counting.initialize, initargs=(config,)))
            for src in raw:
                if src.filename in audit:
                    continue
                totals = Counter()
                observed = 0
                stream = batches(src, config["max_reads_per_file"])
                for i, (counts, groups) in enumerate(bounded_map(pool, stream, workers, config), 1):
                    observed += sum(counts.values())
                    totals.update(counts)
                    for name, data in groups.items():
                        combined[name].add(src.filename, data)
                    if i % 100 == 0:
                        logging.info("%s: %d raw reads", src.filename, sum(totals.values()))
                if not totals:
                    raise ValueError(f"Empty pooled input: {src.filename}")
                if observed != sum(totals.values()) or totals["assigned"] != sum(
                        sum(g.by_input[src.filename].values()) for g in combined.values()):
                    raise ValueError(f"Input accounting mismatch: {src.filename}")
                audit[src.filename] = dict(totals)
                logging.info("%s: %s", src.filename, dict(totals))
                if len(audit) < len(raw):
                    checkpoint(snapshot, signature, audit, combined)
        for name, group in combined.items():
            save(name, group.finish(config["unexpected_top_n"]))
        return audit
    finally:
        for group in combined.values():
            if group.unexpected.db:
                group.unexpected.db.close()
