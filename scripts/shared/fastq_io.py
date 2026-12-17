"""Discover one input source and stream four-line Phred+33 records."""
import gzip
import logging
import zipfile
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

SUFFIX = ".fastqsanger.gz"


@dataclass(frozen=True)
class Source:
    path: Path
    member: str
    size: int
    crc: int | None

    @property
    def filename(self):
        return PurePosixPath(self.member.replace("\\", "/")).name if self.member else self.path.name

    @property
    def condition(self):
        return self.filename.removesuffix(SUFFIX)

    def identity(self):
        stat = self.path.stat()
        return dict(file=self.path.name, member=self.member, size=self.size,
                    crc32=self.crc, source_size=stat.st_size, mtime_ns=stat.st_mtime_ns)


def discover(folder, archive=None, directory=None):
    if archive and directory:
        raise ValueError("Choose only one of --archive or --data-dir")
    files = []
    explicit = archive is not None
    if not directory:
        archives = [archive] if archive else list(folder.glob("*.zip"))
        if len(archives) > 1:
            raise ValueError("Multiple archives, specify --archive")
        archive = next(iter(archives), None)
    if not explicit:
        root = directory or folder
        if root:
            files = [p for p in root.rglob("*" + SUFFIX) if p.is_file()
                     and not p.name.startswith("._") and "__MACOSX" not in p.parts]
    if archive and files:
        raise ValueError("Archived and extracted sources found, specify --archive or --data-dir")
    sources = [Source(p, "", p.stat().st_size, None) for p in files]
    if archive:
        with zipfile.ZipFile(archive) as z:
            for info in z.infolist():
                name = info.filename
                parts = PurePosixPath(name.replace("\\", "/")).parts
                if info.is_dir() or "__MACOSX" in parts or parts[-1].startswith("._"):
                    continue
                if not name.endswith(SUFFIX):
                    logging.warning("Ignoring unrelated member %s", name)
                    continue
                if ".." in parts or len(parts) != 2:
                    logging.warning("Nonstandard archive path %s", name)
                sources.append(Source(archive, name, info.file_size, info.CRC))
    if not sources:
        raise ValueError("No .fastqsanger.gz inputs found")
    result = {}
    seen = set()
    for source in sorted(sources, key=lambda x: x.filename):
        key = source.condition.casefold()
        if not key or key in seen:
            raise ValueError(f"Empty or duplicate condition / filename: {source.filename}")
        seen.add(key)
        result[source.filename] = source
    return result


def records(source):
    with ExitStack() as stack:
        if source.member:
            archive = stack.enter_context(zipfile.ZipFile(source.path))
            raw = stack.enter_context(archive.open(source.member))
            fh = stack.enter_context(gzip.GzipFile(fileobj=raw))
        else:
            fh = stack.enter_context(gzip.open(source.path, "rb"))
        for index, header in enumerate(fh, 1):
            seq, plus, quality = fh.readline(), fh.readline(), fh.readline()
            s = seq.rstrip(b"\r\n").decode("ascii")
            q = quality.rstrip(b"\r\n").decode("ascii")
            error = None
            if not quality:
                error = "truncated_record"
            elif not header.startswith(b"@"):
                error = "header_missing_at"
            elif not plus.startswith(b"+"):
                error = "plus_line_missing"
            elif not s or len(s) != len(q):
                error = "sequence_quality_length_mismatch"
            elif not q.isprintable() or " " in q:
                error = "invalid_phred33"
            yield index, header.rstrip().decode("ascii"), s, plus.rstrip().decode("ascii"), q, error
