"""The merge of partitioned alignments (partition.merge_blocks).

It used to build the merged alignment one column at a time and now copies runs of columns between
insertions; only the insertions are re-aligned.
"""
import sys

import pytest
from Bio import AlignIO

from conftest import REPO


@pytest.fixture(scope="module")
def partition_module():
    sys.path.insert(0, str(REPO))
    return pytest.importorskip("partition")


def test_merge_keeps_every_row_and_aligns_insertions(partition_module, tmp_path):
    # Two partitions of the same reference block. Each has its own insertion (a gap in the
    # reference row), at different places, plus one at the very end.
    a = tmp_path / "a.xmfa"
    a.write_text("> 1:1-12 + cluster1 s1:p1\nACGTAC--GTACGT\n"
                 "> 2:1-14 + cluster1 s1:p1\nACGTACTTGTACGT\n=\n")
    b = tmp_path / "b.xmfa"
    b.write_text("> 1:1-12 + cluster1 s1:p1\nACG-TACGTACGT--\n"
                 "> 2:1-13 + cluster1 s1:p1\nACGGTACGTAC-TCC\n"
                 "> 3:1-12 + cluster1 s1:p1\nACG-TACGTACGT--\n=\n")
    pairs = [(next(AlignIO.parse(str(f), "mauve")), str(f)) for f in (a, b)]
    new_index = {(str(a), 1): 1, (str(a), 2): 2, (str(b), 1): 1, (str(b), 2): 3, (str(b), 3): 4}
    merged = partition_module.merge_blocks(pairs, new_index)
    rows = {rec.name: str(rec.seq) for rec in merged}
    assert sorted(rows) == [1, 2, 3, 4]
    assert len({len(seq) for seq in rows.values()}) == 1, "rows of different length"
    ungapped = {name: seq.replace("-", "") for name, seq in rows.items()}
    assert ungapped == {1: "ACGTACGTACGT", 2: "ACGTACTTGTACGT", 3: "ACGGTACGTACTCC", 4: "ACGTACGTACGT"}
    # reference bases stay in their columns: rows 1 and 4 are identical to the reference
    assert rows[1] == rows[4]
    # the three insertions are still there, as gap columns of the reference
    assert rows[1].count("-") == len(rows[1]) - 12 >= 5
