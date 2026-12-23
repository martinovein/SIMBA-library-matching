"""Resolve technical sequencing inputs without changing biological identifiers."""
from dataclasses import dataclass
import hashlib

from .fastq_io import Source, SUFFIX, discover


@dataclass(frozen=True)
class Group:
    filename: str
    members: tuple

    @property
    def condition(self):
        return self.filename.removesuffix(SUFFIX)

    def identity(self):
        return [s.identity() for s in self.members]


def unique_files(paths):
    """Check links, repeated basenames and possible renamed byte copies."""
    seen, signatures = set(), {}
    for path in paths:
        stat = path.stat()
        keys = {(stat.st_dev, stat.st_ino), path.name.casefold()}
        if seen & keys:
            raise ValueError(f"Duplicate input: {path.name}")
        seen.update(keys)
        with path.open("rb") as stream:
            prefix = stream.read(65536)
            stream.seek(max(0, stat.st_size - 65536))
            key = stat.st_size, hashlib.sha256(prefix + stream.read()).digest()
        for other in signatures.get(key, []):
            from count_nnk_fastq import sha256_file
            if sha256_file(other) == sha256_file(path):
                raise ValueError(f"Duplicate input contents: {path.name} and {other.name}")
        signatures.setdefault(key, []).append(path)


def select(args, folder):
    if args.pooled_raw:
        paths = args.raw_file or sorted(p for p in folder.iterdir() if p.is_file()
                                        and p.name.endswith((".fastq.gz", ".fq.gz")))
        if not paths or any(not p.name.endswith((".fastq.gz", ".fq.gz")) for p in paths):
            raise ValueError("Select pooled .fastq.gz or .fq.gz files with --raw-file")
        if not args.raw_file and any("_R2_" in p.name for p in paths):
            raise ValueError("Paired reads detected. Select single-end inputs with --raw-file")
        unique_files(paths)
        return [Source(p, "", p.stat().st_size, None) for p in paths], {}
    archives = args.archive or ([] if args.data_dir else sorted(folder.glob("*.zip")))
    if not archives:
        found = discover(folder, directory=args.data_dir)
        return [], {k: Group(k, (v,)) for k, v in found.items()}
    if not args.archive and any(folder.rglob("*" + SUFFIX)):
        raise ValueError("Archived and extracted sources found, specify --archive or --data-dir")
    unique_files(archives)
    sets = [discover(None, archive=p) for p in archives]
    if not args.barcodes and any(s.keys() != sets[0].keys() for s in sets):
        raise ValueError("Different archive condition sets. Select compatible archives with --archive")
    manifests = {tuple((k, v.crc, v.size) for k, v in s.items()) for s in sets}
    if len(manifests) != len(sets):
        raise ValueError("Duplicate archive member contents")
    names = sorted(set().union(*sets))
    return [], {k: Group(k, tuple(s[k] for s in sets if k in s)) for k in names}


def input_id(src):
    return src.path.name if src.member or not src.path.name.endswith(SUFFIX) else "extracted"
