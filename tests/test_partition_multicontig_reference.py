"""Regression: a partitioned run lost alignment wherever an LCB crossed a contig boundary of the reference.

parsnp_core concatenates the reference's contigs, and an LCB can run from one contig into the next. The
partition merge compared the partitions' LCBs in per-contig coordinates, taken from the contig each LCB
starts in. One partition can report a stretch as a single LCB starting in contig 1 and another as two
LCBs, the second starting in contig 2; the same bases were then filed under different contigs and dropped
from the intersection. With the MERS reference cut into four contigs, 17% of the alignment was lost.
"""
import re

from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta

CONTIGS = (12000, 8000, 5000)   # cut points; the rest is the fourth contig


def _reference_blocks(xmfa):
    """[(start, end, contig, offset)] of the reference rows, in 1-based concatenated coordinates."""
    blocks = []
    for line in open(xmfa):
        m = re.match(r"> ?1:(\d+)-(\d+) \+ cluster\d+ s(\d+):p(\d+)", line)
        if m:
            blocks.append(tuple(int(x) for x in m.groups()))
    return blocks


def test_partitioned_run_keeps_blocks_that_cross_reference_contigs(run_parsnp, tmp_path):
    ref = read_fasta(MERS_REF_FNA)[0][1]
    pieces, pos = [], 0
    for n in CONTIGS:
        pieces.append(ref[pos:pos + n])
        pos += n
    pieces.append(ref[pos:])
    multi_ref = tmp_path / "ref4.fna"
    multi_ref.write_text("".join(f">ctg{i}\n{seq}\n" for i, seq in enumerate(pieces)))
    args = ("-r", multi_ref, "-d", MERS_GENOMES, "-c", "-p", 2, "--skip-phylogeny")

    _, whole = run_parsnp(*args, "--no-partition", outdir=tmp_path / "whole")
    _, parts = run_parsnp(*args, "--min-partition-size", 10, outdir=tmp_path / "parts")

    whole_bases = sum(e - s + 1 for s, e, _, _ in _reference_blocks(whole / "parsnp.xmfa"))
    part_blocks = _reference_blocks(parts / "parsnp.xmfa")
    part_bases = sum(e - s + 1 for s, e, _, _ in part_blocks)
    assert whole_bases > 0.95 * len(ref)
    # partitioning costs a little at block ends, not whole regions (it kept 83% before the fix)
    assert part_bases > 0.98 * whole_bases, (part_bases, whole_bases)

    # every block is labeled with the contig it starts in (parsnp_core orders contigs by length)
    lengths = sorted((len(p) for p in pieces), reverse=True)
    for start, _, contig, offset in part_blocks:
        assert offset < lengths[contig - 1], (start, contig, offset)
        assert sum(lengths[:contig - 1]) + offset == start - 1, (start, contig, offset)
