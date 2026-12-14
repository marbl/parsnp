"""Regression: parsnp.maf was invalid when an LCB ran across a contig boundary of the reference.

parsnp_core concatenates the reference's contigs, so one LCB can cover the end of one contig and the start
of the next. The XMFA expresses that in concatenated coordinates, but the MAF row was written against the
contig the LCB starts in, e.g. "ref#ctgA  start 48  size 19954  srcSize 12000". Such blocks are now cut at
the contig boundary.
"""
import re
import shutil

from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def revcomp(s):
    return "".join(COMP.get(c, "N") for c in reversed(s))


def write_fasta(path, records):
    with open(path, "w") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            fh.writelines(seq[i:i + 70] + "\n" for i in range(0, len(seq), 70))


def maf_blocks(path):
    """[[(source, start, size, strand, srcSize, text), ...], ...]"""
    blocks = []
    for line in open(path):
        if line.startswith("a"):
            blocks.append([])
        elif line.startswith("s"):
            _, src, start, size, strand, src_size, text = line.split()
            blocks[-1].append((src, int(start), int(size), strand, int(src_size), text))
    return blocks


def check_maf(maf, sources):
    """Every row must be a real stretch of its source sequence; returns bases written per source."""
    written = {}
    blocks = maf_blocks(maf)
    assert blocks
    for block in blocks:
        assert len({len(row[5]) for row in block}) == 1, "rows of a block differ in length"
        for src, start, size, strand, src_size, text in block:
            seq = sources[src]
            bases = text.replace("-", "").upper()
            where = f"{src} start {start} size {size} srcSize {src_size}"
            assert src_size == len(seq), where
            assert size == len(bases), where
            assert start + size <= src_size, f"row runs past the end of its sequence: {where}"
            # parsnp_core stores every base that is not A, C, G or T as N
            seq = re.sub("[^ACGT]", "N", seq)
            strand_seq = seq if strand == "+" else revcomp(seq)
            assert bases == strand_seq[start:start + size], f"row does not match its sequence: {where}"
            written[src] = written.get(src, 0) + size
    return written, blocks


def test_blocks_are_cut_at_reference_contig_boundaries(run_parsnp, tmp_path):
    ref = read_fasta(MERS_REF_FNA)[0][1].upper()
    multi_ref = tmp_path / "ref4.fna"
    ref_contigs = [("ctgA", ref[:12000]), ("ctgB", ref[12000:20000]), ("ctgC", ref[20000:25000]), ("ctgD", ref[25000:])]
    write_fasta(multi_ref, ref_contigs)
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    sources = {f"ref4#{name}": seq for name, seq in ref_contigs}
    originals = sorted(MERS_GENOMES.glob("*.fna"))[:4]
    for f in originals[:2]:
        shutil.copy(f, genomes / f.name)
        hdr, seq = read_fasta(f)[0]
        sources[f"{f.stem}#{hdr.split()[0]}"] = seq.upper()
    # one genome on the reverse strand, one in two contigs
    seq = read_fasta(originals[2])[0][1].upper()
    write_fasta(genomes / "reversed.fna", [("rev", revcomp(seq))])
    sources["reversed#rev"] = revcomp(seq)
    seq = read_fasta(originals[3])[0][1].upper()
    write_fasta(genomes / "split.fna", [("part1", seq[:16000]), ("part2", seq[16000:])])
    sources["split#part1"], sources["split#part2"] = seq[:16000], seq[16000:]

    _, out = run_parsnp("-r", multi_ref, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny")

    written, blocks = check_maf(out / "parsnp.maf", sources)
    # the alignment covers nearly all of every reference contig, so each contig must appear
    for name, seq in ref_contigs:
        assert written.get(f"ref4#{name}", 0) > 0.9 * len(seq), name
    assert any(row[3] == "-" for block in blocks for row in block)
    # nothing was lost by cutting: the MAF holds as many reference bases as the XMFA
    xmfa_ref_bases, keep = 0, False
    for line in open(out / "parsnp.xmfa"):
        if line.startswith(">"):
            keep = line.replace("> ", ">").startswith(">1:")
        elif keep and not line.startswith(("#", "=")):
            xmfa_ref_bases += len(line.strip().replace("-", ""))
    assert sum(n for src, n in written.items() if src.startswith("ref4#")) == xmfa_ref_bases


def test_single_contig_reference_maf_is_valid(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    hdr, seq = read_fasta(MERS_REF_FNA)[0]
    sources = {f"{MERS_REF_FNA.stem}#{hdr.split()[0]}": seq.upper()}
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:5]:
        shutil.copy(f, genomes / f.name)
        hdr, seq = read_fasta(f)[0]
        sources[f"{f.stem}#{hdr.split()[0]}"] = seq.upper()
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny")
    check_maf(out / "parsnp.maf", sources)
