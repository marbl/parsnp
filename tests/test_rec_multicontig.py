"""Regression: parsnp.rec must use per-contig coordinates for multi-contig references.

harvesttools reads column 1 of parsnp.rec as the 1-based index of the reference contig and columns 2-3 as
positions within that contig. parsnp used to write concatenated-reference positions with contig 1 (or a
wrong contig) for multi-FASTA references, so recombination filtering hit the wrong regions.
"""
import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta

SPLIT = 18000  # first (longer) contig length; the reference .ref file is sorted longest-first


@pytest.fixture
def two_contig_ref(tmp_path):
    (_, seq), = read_fasta(MERS_REF_FNA)
    assert SPLIT > len(seq) - SPLIT
    p = tmp_path / "England1_2contigs.fna"
    p.write_text(f">ctgA\n{seq[:SPLIT]}\n>ctgB\n{seq[SPLIT:]}\n")
    return p, [SPLIT, len(seq) - SPLIT]


def _rec_rows(out):
    rows = []
    for line in (out / "parsnp.rec").read_text().splitlines():
        f = line.split("\t")
        rows.append((int(f[0]), int(f[1]), int(f[2])))
    return rows


def test_rec_coordinates_multicontig_mers(run_parsnp, tmp_path, two_contig_ref):
    ref2, lens = two_contig_ref
    _, out1 = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-x", "-p", 2, "--skip-phylogeny",
                         outdir=tmp_path / "single")
    _, out2 = run_parsnp("-r", ref2, "-d", MERS_GENOMES, "-x", "-p", 2, "--skip-phylogeny",
                         outdir=tmp_path / "multi")
    single, multi = _rec_rows(out1), _rec_rows(out2)
    assert multi, "PhiPack found no recombination on MERS; test would be vacuous"
    offsets = [0, lens[0]]
    for chrom, start, end in multi:
        assert 1 <= chrom <= len(lens), f"contig index {chrom} out of range"
        assert 1 <= start <= end <= lens[chrom - 1], f"{chrom}:{start}-{end} outside contig of {lens[chrom-1]} bp"
    # Same sites as with the single-contig reference, once mapped back to concatenated positions
    # (ends may be clipped at a contig boundary).
    assert sorted(s + offsets[c - 1] for c, s, _ in multi) == sorted(s for _, s, _ in single)


@pytest.mark.parametrize("start, end, expected", [
    (10, 60, [(10, 1, 10, 60)]),                                     # inside the first contig
    (150, 180, [(150, 2, 50, 80)]),                                  # inside the second
    (100, 100, [(100, 1, 100, 100)]),                                # last base of a contig
    (101, 101, [(101, 2, 1, 1)]),                                    # first base of the next
    (90, 110, [(90, 1, 90, 100), (101, 2, 1, 10)]),                  # across one boundary
    (90, 320, [(90, 1, 90, 100), (101, 2, 1, 200), (301, 3, 1, 20)]),  # across two
    (-20, 30, [(1, 1, 1, 30)]),                                      # starts before the reference
    (340, 400, [(340, 3, 40, 50)]),                                  # runs past its end
    (351, 400, []),                                                  # entirely past its end
])
def test_rec_interval_is_split_at_contig_boundaries(parsnp_module, start, end, expected):
    """Contigs of 100, 200 and 50 bases: concatenated positions 1-100, 101-300 and 301-350."""
    assert parsnp_module.rec_intervals(start, end, [100, 200, 50]) == expected

