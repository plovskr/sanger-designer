from struct import pack

import pytest

from sanger_designer.sequence_io import read_sequence, read_sequence_bytes


GENBANK = (
    b"LOCUS       test                       4 bp    DNA     circular UNK 01-JAN-1980\n"
    b"ORIGIN\n        1 acgt\n//\n"
)


def test_sequence_formats_agree(tmp_path) -> None:
    # A SnapGene cookie and a circular DNA packet.
    dna = pack(">BI8sHHH", 9, 14, b"SnapGene", 1, 14, 14) + pack(">BIB4s", 0, 5, 1, b"acgt")
    path = tmp_path / "test.DNA"
    path.write_bytes(dna)
    assert read_sequence(path) == "ACGT"
    assert read_sequence_bytes(GENBANK, "test.gbk") == "ACGT"
    assert read_sequence_bytes(b"\xef\xbb\xbf>test\r\nacgt\r\n", "test.fa") == "ACGT"
    assert read_sequence_bytes(b"1 ac gt", "test.txt") == "ACGT"


def test_repeated_genbank_origin_is_rejected() -> None:
    repeated = GENBANK.replace(b"//", b"ORIGIN\n        1 acgt\n//")
    with pytest.raises(ValueError, match="multiple ORIGIN"):
        read_sequence_bytes(repeated.replace(b"\n", b"\r"), "test.gb")
