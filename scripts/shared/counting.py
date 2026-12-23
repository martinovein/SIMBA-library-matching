"""Strict matching for both designs. Each process owns its lookup and streams."""
from collections import Counter
from itertools import islice
import sqlite3
import time

from .fastq_io import records

_SETTINGS = None


def initialize(settings):
    global _SETTINGS
    _SETTINGS = settings


class Unexpected:
    """Spill grouped orientation counts before the dictionary grows too large."""
    def __init__(self):
        self.pending = Counter()
        self.db = None

    def add(self, dna, orientation):
        self.pending[dna, orientation] += 1
        if len(self.pending) >= 50000:
            self.flush()

    def flush(self):
        if self.db is None:
            self.db = sqlite3.connect("")  # private temporary disk database
            self.db.execute("CREATE TABLE hits(dna TEXT PRIMARY KEY, f INTEGER, r INTEGER)")
        with self.db:
            self.db.executemany(
                "INSERT INTO hits VALUES(?,?,?) ON CONFLICT(dna) DO UPDATE "
                "SET f=f+excluded.f,r=r+excluded.r",
                ((d, n if o == "forward" else 0, n if o != "forward" else 0)
                 for (d, o), n in self.pending.items()))
        self.pending.clear()

    def collect(self, result, limit):
        if not self.pending and not self.db:
            return
        self.flush()
        for dna, f, r in self.db.execute(
                "SELECT dna,f,r FROM hits ORDER BY f+r DESC,dna LIMIT ?", (limit,)):
            result.unexpected[dna] = f + r
            result.unexpected_orientation[dna].update(forward=f, reverse_complement=r)


def worker(task):
    return count(*task, _SETTINGS)


def consume(result, stream, params, unexpected):
    """Apply the same downstream logic to each assigned stream or batch."""
    import count_nnk_fastq as nnk
    start = time.perf_counter()
    lengths = set(params.get("insert_lengths") or params["expected_lengths"])
    classic = params.get("library_type") == "classic"
    left, right = params["anchor5"], params["anchor3"]
    inserts = Counter()
    external = 0
    for index, _, seq, _, qual, error in stream:
        result.total_reads += 1
        result.read_lengths[len(seq)] += 1
        if error:
            result.category_counts["malformed"] += 1
            if len(result.malformed_messages) < 20:
                result.malformed_messages.append(f"record {index}: {error}")
            continue
        if not classic:
            scores = qual.encode("ascii")
            result.total_bases += len(scores)
            result.mean_quality_sum += sum(scores) / len(scores) - 33
            result.q20_bases += len(scores.translate(None, bytes(range(53))))
            result.q30_bases += len(scores.translate(None, bytes(range(63))))
        ext = nnk.extract_read(seq, qual, left, right)
        if ext and not ext.reason:
            result.orientation_counts[ext.orientation] += 1
            size = len(ext.coding)
            inserts[size] += 1
            external += len(seq) > len(left) + size + len(right)
            if classic and size in lengths and set(ext.coding) - nnk.DNA_BASES:
                result.category_counts["ambiguous_base"] += 1
                continue
        category, coding, key = nnk.classify_extracted(
            ext, params["min_base_quality"], params.get("min_mean_quality"),
            params["max_n"], lengths, params["seq_to_variant"], params["seq_to_control"])
        result.category_counts[category] += 1
        if category == "mapped_nnk":
            result.dna_counts[key] += 1
        elif category == "mapped_control":
            result.control_counts[key] += 1
        elif category == "unexpected":
            unexpected.add(coding, ext.orientation)
    return inserts, external, time.perf_counter() - start


def finish(result, inserts, external, seconds, breakdown):
    import count_nnk_fastq as nnk
    from .fastq_io import SUFFIX
    if result.total_reads != sum(result.category_counts.values()):
        raise RuntimeError("Read conservation failure")
    data = nnk.serialize_sample_result(result)
    data.update(insert_lengths=dict(inserts), external=external, by_input=breakdown,
                seconds=seconds, condition=result.sample.fastq_filename.removesuffix(SUFFIX))
    return data


def count(source, sample, params):
    import count_nnk_fastq as nnk
    from .inputs import input_id
    members = getattr(source, "members", (source,))
    result = nnk.SampleResult(sample=sample, file_size=sum(m.size for m in members))
    inserts = Counter()
    breakdown = {lane: {} for lane in params.get("input_ids", ())}
    external = seconds = 0
    unexpected = Unexpected()
    try:
        for member in members:
            before = result.category_counts.copy()
            stream = islice(records(member), params.get("max_reads_per_file"))
            hist, extra, elapsed = consume(result, stream, params, unexpected)
            parts = result.category_counts - before
            if not parts:
                raise ValueError(f"Empty FASTQ: {member.path.name}/{member.filename}")
            breakdown[input_id(member)] = dict(parts)
            inserts.update(hist)
            external += extra
            seconds += elapsed
        unexpected.collect(result, params.get("unexpected_top_n", -1))
    finally:
        if unexpected.db:
            unexpected.db.close()
    return finish(result, inserts, external, seconds, breakdown)
