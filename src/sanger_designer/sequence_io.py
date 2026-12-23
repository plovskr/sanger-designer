"""Read one plasmid sequence from a local file or an upload."""

from collections.abc import Callable
from io import BytesIO, StringIO
from pathlib import Path
import re
from struct import error as StructError
from warnings import warn
from xml.parsers.expat import ExpatError

from Bio import SeqIO


DNA_RE = re.compile(r"^[ACGT]+$", re.IGNORECASE)
TEXT_FORMATS = {".fa": "fasta", ".fasta": "fasta", ".gb": "genbank", ".gbk": "genbank"}


def normalize_sequence(sequence: str) -> str:
    seq = re.sub(r"[\s\d]", "", sequence.upper())
    if seq and not DNA_RE.fullmatch(seq):
        raise ValueError("sequence contains unsupported bases")
    return seq


def read_sequence(path: str | Path, *, on_warning: Callable[[str], None] = warn) -> str:
    path = Path(path)
    return read_sequence_bytes(path.read_bytes(), path.name, on_warning=on_warning)


def read_sequence_bytes(data: bytes, filename: str, *, on_warning: Callable[[str], None] = warn) -> str:
    suffix = Path(filename).suffix.lower()
    if suffix == ".dna":
        return _read_record(BytesIO(data), "snapgene", on_warning)
    return read_sequence_text(data.decode("utf-8-sig"), suffix=suffix, on_warning=on_warning)


def read_sequence_text(text: str, *, suffix: str = "", on_warning: Callable[[str], None] = warn) -> str:
    handle = StringIO(text.lstrip(), newline=None)
    text = handle.getvalue()
    fmt = TEXT_FORMATS.get(suffix)
    if fmt is None:
        # Plain text files can also contain a FASTA or GenBank record.
        if text.startswith(">"):
            fmt = "fasta"
        elif re.search(r"^LOCUS\b", text, re.MULTILINE):
            fmt = "genbank"
        else:
            return _validate_sequence(text)
    # SeqIO may concatenate repeated ORIGIN blocks within a single record.
    if fmt == "genbank" and len(re.findall(r"^ORIGIN\b", text, re.MULTILINE)) > 1:
        raise ValueError("GenBank input contains multiple ORIGIN blocks")
    return _read_record(handle, fmt, on_warning)


def _read_record(handle: BytesIO | StringIO, fmt: str, on_warning: Callable[[str], None]) -> str:
    try:
        record = SeqIO.read(handle, fmt)
        sequence = str(record.seq)
    except (ValueError, StructError, ExpatError) as exc:
        raise ValueError(f"Cannot read {fmt} file: {exc}") from exc
    if record.annotations.get("topology") == "linear":
        on_warning("The input is marked as linear. It will be treated as circular.")
    return _validate_sequence(sequence)


def _validate_sequence(sequence: str) -> str:
    seq = normalize_sequence(sequence)
    if not seq:
        raise ValueError("input sequence is empty")
    return seq
