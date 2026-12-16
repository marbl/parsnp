"""--snp-distances writes the pairwise core-SNP distance matrix (#70, #172)."""
from itertools import combinations

from Bio import SeqIO

from conftest import MERS_GENOMES, MERS_REF_FNA


def read_matrix(path):
    lines = [l.split("\t") for l in path.read_text().splitlines()]
    names = lines[0][1:]
    assert [l[0] for l in lines[1:]] == names
    return names, [[int(x) for x in l[1:]] for l in lines[1:]]


def test_distances_from_small_alignment(parsnp_module, tmp_path):
    aln = tmp_path / "in.mblocks"
    #                 a vs b: columns 2 and 4 differ; column 3 has N in c only
    aln.write_text(">a.fna\nACGTA\n>b.fna\nAGGAA\n>c name.fna\nACNTn\n")
    out = tmp_path / "d.tsv"
    assert parsnp_module.write_snp_distances(str(aln), str(out)) == (3, 5)
    assert out.read_text() == (
        "genome\ta.fna\tb.fna\tc name.fna\n"
        "a.fna\t0\t2\t0\n"
        "b.fna\t2\t0\t2\n"
        "c name.fna\t0\t2\t0\n")
    # Same result when the columns are processed in several chunks.
    parsnp_module.write_snp_distances(str(aln), str(tmp_path / "d2.tsv"), chunk=2)
    assert (tmp_path / "d2.tsv").read_text() == out.read_text()


def test_distances_on_mers(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-c", "--snp-distances", "--skip-phylogeny")
    recs = list(SeqIO.parse(out / "parsnp.snps.mblocks", "fasta"))
    names, dist = read_matrix(out / "parsnp.snp_distances.tsv")
    assert names == [r.description for r in recs]
    assert max(map(max, dist)) > 0
    for i, j in combinations(range(len(recs)), 2):
        expected = sum(1 for a, b in zip(str(recs[i].seq).upper(), str(recs[j].seq).upper())
                       if a != b and a in "ACGT" and b in "ACGT")
        assert dist[i][j] == dist[j][i] == expected
    assert all(dist[i][i] == 0 for i in range(len(recs)))


def test_not_written_by_default(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-c", "--skip-phylogeny")
    assert not (out / "parsnp.snp_distances.tsv").exists()


def test_distances_count_the_vcf_records_with_filter_pass_or_n(run_parsnp):
    """The rule in the README: the matrix counts the VCF records with FILTER PASS or N (the columns of
    parsnp.snps.mblocks), and leaves out those removed by another filter (here REC, from -x)."""
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-c", "-x", "--vcf", "--snp-distances",
                        "--skip-phylogeny")
    names, dist = read_matrix(out / "parsnp.snp_distances.tsv")
    expected = [[0] * len(names) for _ in names]
    filters = set()
    for line in (out / "parsnp.vcf").read_text().splitlines():
        if line.startswith("##"):
            continue
        f = line.split("\t")
        if line.startswith("#"):
            assert f[9:] == names
            continue
        filters.add(f[6])
        if f[6] not in ("PASS", "N"):
            continue
        alleles = [f[3]] + f[4].split(",")
        bases = [alleles[int(g)] for g in f[9:]]
        for i, j in combinations(range(len(names)), 2):
            if bases[i] != bases[j] and bases[i] in "ACGT" and bases[j] in "ACGT":
                expected[i][j] += 1
                expected[j][i] += 1
    assert {"PASS", "N", "REC"} <= filters   # the example exercises all three cases
    assert dist == expected
