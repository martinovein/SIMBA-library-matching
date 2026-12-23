"""Compare a bounded paired prefix with archived split members by exact read ID."""
import argparse
from collections import Counter, defaultdict
from itertools import islice
import json
from pathlib import Path
import sys

import count_nnk_fastq as nnk
from shared import barcodes, concordance, experiment, fastq_io
from shared.reference import load_classic


def checked(src, start, stop):
    for i, header, seq, _, qual, error in islice(fastq_io.records(src), start, stop):
        if error:
            raise ValueError(f"{src.filename} record {i}: {error}")
        yield header.split()[0], seq, qual


def compare(args):
    folder = args.experiment_dir
    meta = args.barcodes or barcodes.discover(folder)
    names, lookup = barcodes.load(meta)
    reverse = {n: r for options in lookup[2].values() for r, group in options.items() for n in group}
    book = args.workbook
    if not book:
        books = [p for p in folder.glob("*.xlsx") if not p.name.startswith("~$")]
        if len(books) != 1:
            raise ValueError("Select exactly one --workbook")
        book = books[0]
    bundle = load_classic(book, None, None)
    if bundle.expected_lengths != [args.insert_length]:
        raise ValueError("Expected one confirmed reference length")
    split = fastq_io.discover(None, archive=args.archive)
    if set(names) != {src.condition for src in split.values()}:
        raise ValueError("Archive and barcode conditions differ")
    raw = fastq_io.Source(args.raw_file, "", args.raw_file.stat().st_size, None)
    ids = {}
    for key, seq, qual in checked(raw, args.skip, args.skip + args.limit):
        if key in ids:
            raise ValueError("Duplicate raw read ID")
        ids[key] = (seq, qual)
    old = {}
    for source in split.values():
        for key, seq, qual in checked(source, 0, args.member_limit):
            if key in ids:
                if key in old:
                    raise ValueError("Duplicate historical read ID")
                old[key] = (source.condition, seq, qual)
    if not old:
        raise ValueError("No matching IDs. Check the lane/archive pairing")
    peptides = {r["Name"]: r["peptide_id"] for r in bundle.rows}
    stages = [Counter(), Counter()]
    dna = [defaultdict(Counter), defaultdict(Counter)]
    pep = [defaultdict(Counter), defaultdict(Counter)]

    def match(side, name, seq, qual):
        ext = nnk.extract_read(seq, qual, bundle.anchor5, bundle.anchor3)
        category, _, entry = nnk.classify_extracted(ext, 20, None, 0, {args.insert_length},
                                                    bundle.seq_to_variant, {})
        if ext and not ext.reason and len(ext.coding) == args.insert_length and set(ext.coding)-nnk.DNA_BASES:
            category = "ambiguous_base"
        stages[side][category] += 1
        if entry:
            dna[side][name][entry] += 1
            pep[side][name][peptides[entry]] += 1
            return name, peptides[entry]
        return None

    assignments, effects, evidence = Counter(), defaultdict(Counter), Counter()
    for key, (seq, qual) in ids.items():
        hit, why = barcodes.assign(seq.upper(), lookup, bundle.anchor3)
        historical = old.get(key)
        category = concordance.assignment(historical[0] if historical else None,
                                          hit[0] if hit else None, why == "ambiguous", bool(historical))
        assignments[category] += 1
        if not historical:
            evidence["no_archive_id_with_pooled_hit"] += int(bool(hit))
            continue
        before = match(0, *historical)
        after = None
        if hit:
            name, left, end = hit
            after = match(1, name, seq[left:end], qual[left:end])
            if category == "different":
                prior, trimmed, _ = historical
                boundary = left + len(trimmed)
                internal = (boundary < end and seq[left:boundary] == trimmed
                            and seq.startswith(reverse[prior], boundary))
                evidence["shorter_prefix_with_internal_reverse"] += int(internal)
                evidence["internal_and_recovered"] += int(internal and not before and bool(after))
            if before and after:
                evidence["matched_changed_condition"] += int(before[0] != after[0])
                evidence["matched_changed_peptide"] += int(before[1] != after[1])
        effects[category][concordance.contribution(before, after)] += 1
    if sum(assignments.values()) != len(ids) or sum(map(sum, (e.values() for e in effects.values()))) != len(old):
        raise ValueError("Comparison accounting mismatch")
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=False)
    report = dict(version=nnk.PIPELINE_VERSION, git=experiment.git_version(), command=sys.argv,
                  input=raw.identity(), archive=args.archive.name, barcode_sha256=nnk.sha256_file(meta),
                  workbook_sha256=nnk.sha256_file(book), sampled=len(ids), paired=len(old),
                  conditions=len(names), dna_entries=len(bundle.rows), peptides=len(bundle.groups),
                  assignments=assignments, fractions={k: v/len(ids) for k,v in assignments.items()},
                  paired_effects=effects, evidence=evidence, historical_stages=stages[0], pooled_stages=stages[1],
                  dna=concordance.matrices(out, "dna", names, len(bundle.rows), *dna),
                  peptide=concordance.matrices(out, "peptide", names, len(bundle.groups), *pep))
    experiment.dump(out / "comparison.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("experiment-dir", "raw-file", "archive", "output-dir"):
        parser.add_argument("--"+arg, required=True, type=Path)
    parser.add_argument("--insert-length", required=True, type=int)
    parser.add_argument("--barcodes", type=Path)
    parser.add_argument("--workbook", type=Path)
    parser.add_argument("--limit", type=int, default=100000)
    parser.add_argument("--skip", type=int, default=0)
    parser.add_argument("--member-limit", type=int, default=5000)
    compare(parser.parse_args())
