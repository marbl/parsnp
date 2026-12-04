"""Regression: an LCB that overlapped the previous one on the reference was written with wrong coordinates.

writeOutput trims the leading columns of such an LCB, but the loop that counted them never advanced, the
new start was computed from the whole reference row for every genome, and the overlap was one base short.
The XMFA then held records such as "> 1:27194-27193" (start after end) followed by 27 bases, i.e. block
coordinates that no longer matched the sequence, which every later step (MAF, VCF, Gingr) relies on.

LCBs overlap on the reference when genomes are diverged and carry duplications, so the genomes here are
rearranged, mutated copies of the MERS reference made with a fixed recipe (no `random`, so they are the
same on every Python version). Needs a parsnp_core built from this checkout (bin/parsnp_core or
$PARSNP_CORE); skipped otherwise.
"""
import os
import re

import pytest

from conftest import MERS_REF_FNA, REPO, read_fasta

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
# (seed, SNPs per 1000 bases, inversions, translocations, duplications, contigs) per genome
RECIPES = {
    "junction": [(5500, 33, 1, 0, 1, 1), (5501, 21, 2, 1, 2, 3), (5502, 6, 0, 0, 2, 1)],
    "nested": [(17200, 5, 1, 0, 2, 3), (17201, 41, 0, 0, 2, 2), (17202, 32, 1, 0, 2, 5)],
    # reverse-complemented, this set has an LCB that is too short to be written
    "short": [(1370, 41, 0, 1, 1, 2), (1371, 42, 0, 0, 2, 3), (1372, 4, 2, 1, 2, 1)],
}
# The same sets with every contig of every genome reverse-complemented, as a check of reverse-strand
# coordinates in general. They do not reach the trimming of a reverse-strand row: no trimmed LCB with
# such a row turned up in about 5,600 generated sets, although reverse-strand rows are common in them.
for _name in ("junction", "nested", "short"):
    RECIPES[_name + "_reversed"] = RECIPES[_name]


def revcomp(s):
    return "".join(COMP.get(c, "N") for c in reversed(s))


class Lcg:
    """Small linear congruential generator, so the genomes do not depend on the Python version."""
    def __init__(self, seed):
        self.state = seed & 0xFFFFFFFF

    def below(self, n):
        self.state = (1664525 * self.state + 1013904223) & 0xFFFFFFFF
        return (self.state >> 8) % n


def variant(anc, seed, snp_per_1000, n_inv, n_move, n_dup, n_contigs):
    """`anc` with inversions, translocations and duplications, then SNPs, then cut into shuffled contigs."""
    r = Lcg(seed)
    s = anc
    for _ in range(n_inv):
        a = r.below(len(s) - 3000); b = a + 200 + r.below(2500)
        s = s[:a] + revcomp(s[a:b]) + s[b:]
    for _ in range(n_move):
        a = r.below(len(s) - 3000); b = a + 200 + r.below(2500)
        seg = s[a:b]; s = s[:a] + s[b:]; c = r.below(len(s)); s = s[:c] + seg + s[c:]
    for _ in range(n_dup):
        a = r.below(len(s) - 3000); b = a + 200 + r.below(1500); c = r.below(len(s))
        s = s[:c] + s[a:b] + s[c:]
    out = []
    for ch in s:
        if r.below(1000) < snp_per_1000 and ch in "ACGT":
            ch = "ACGT"[("ACGT".index(ch) + 1 + r.below(3)) % 4]
        out.append(ch)
    s = "".join(out)
    cuts = sorted({1000 + r.below(len(s) - 2000) for _ in range(n_contigs - 1)})
    parts = [s[a:b] for a, b in zip([0] + cuts, cuts + [len(s)])]
    order = list(range(len(parts)))
    for i in range(len(order) - 1, 0, -1):
        j = r.below(i + 1); order[i], order[j] = order[j], order[i]
    return [(f"contig{n + 1}", revcomp(parts[i]) if r.below(2) else parts[i]) for n, i in enumerate(order)]


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


@pytest.mark.parametrize("recipe", sorted(RECIPES))
def test_every_xmfa_record_matches_its_coordinates(run_parsnp, tmp_path, recipe):
    if _source_built_core() is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    ancestor = read_fasta(MERS_REF_FNA)[0][1].upper()
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    contigs = {}   # file name -> contig sequences, in file order
    for n, spec in enumerate(RECIPES[recipe]):
        recs = variant(ancestor, *spec)
        if recipe.endswith("_reversed"):
            recs = [(hdr, revcomp(seq)) for hdr, seq in recs]
        contigs[f"v{n}.fna"] = [seq for _, seq in recs]
        with open(genomes / f"v{n}.fna", "w") as fh:
            for hdr, seq in recs:
                fh.write(f">{hdr}\n")
                fh.writelines(seq[i:i + 70] + "\n" for i in range(0, len(seq), 70))
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-u", "-p", 2, "--skip-phylogeny", "--no-maf",
                        "--no-partition")
    ref = next(out.glob("*.ref"))
    contigs[ref.name] = [seq.upper() for _, seq in read_fasta(ref)]

    xmfa = (out / "parsnp.xmfa").read_text()
    names = dict(zip(re.findall(r"(?m)^##SequenceIndex (\d+)", xmfa), re.findall(r"(?m)^##SequenceFile (\S+)", xmfa)))
    records = re.findall(r"(?m)^> ?(\d+):(\d+)-(\d+) ([+-]) cluster\d+ s(\d+):p(\d+)\n((?:[^>=#].*\n)*)", xmfa)
    assert len(records) > 20
    ref_intervals = []
    aligned = {name: [] for name in contigs}   # 1-based inclusive, in the coordinates of the whole file
    for idx, start, end, strand, contig, pos, body in records:
        aligned[names[idx]].append((int(start), int(end)))
        start, end, pos = int(start), int(end), int(pos)
        bases = body.replace("\n", "").replace("-", "").upper()
        where = f"{names[idx]}:{start}-{end}"
        assert end - start + 1 == len(bases), f"{where} holds {len(bases)} bases"
        source = contigs[names[idx]][int(contig) - 1]
        expected = source[pos:pos + len(bases)] if strand == "+" else revcomp(source[pos - len(bases):pos])
        assert bases == expected, f"{where} does not match contig {contig} at offset {pos}"
        if idx == "1":
            ref_intervals.append((start, end))
    ref_intervals.sort()
    # the header counts the LCBs that are in the file (one too short to be written used to be counted)
    assert int(re.search(r"(?m)^#IntervalCount (\d+)", xmfa).group(1)) == len(ref_intervals) == xmfa.count("\n=")
    overlaps = [(a, b) for a, b in zip(ref_intervals, ref_intervals[1:]) if b[0] <= a[1]]
    assert not overlaps, f"LCBs overlap on the reference: {overlaps[:3]}"

    # Nothing may be lost by trimming: every base of a genome is in an LCB or in parsnp.unalign.
    # (Checked for single-contig genomes, whose file coordinates are those of the XMFA.)
    unaligned = {name: [] for name in contigs}   # 0-based inclusive start, sequence
    for chunk in (out / "parsnp.unalign").read_text().split("=\n"):
        if chunk.strip():
            header, _, body = chunk.partition("\n")
            m = re.match(r">\d+:(\d+)-(\d+) \+ (\S+)$", header)
            unaligned[m.group(3)].append((int(m.group(1)), body.replace("\n", "")))
    checked = 0
    for name, seqs in contigs.items():
        if len(seqs) != 1:
            continue
        checked += 1
        covered = [False] * len(seqs[0])
        for start, end in aligned[name]:
            covered[start - 1:end] = [True] * (end - start + 1)
        for start, seq in unaligned[name]:
            assert seq.upper() == seqs[0][start:start + len(seq)], f"{name}: unaligned record at {start} is wrong"
            assert not any(covered[start:start + len(seq)]), f"{name}: unaligned record at {start} is in an LCB"
        for start, seq in unaligned[name]:
            covered[start:start + len(seq)] = [True] * len(seq)
        missing = [i for i, c in enumerate(covered) if not c]
        assert not missing, f"{name}: {len(missing)} bases in neither parsnp.xmfa nor parsnp.unalign, e.g. {missing[:5]}"
    assert checked >= 1
