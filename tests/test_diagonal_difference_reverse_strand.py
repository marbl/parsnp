"""The diagonal difference check (-D) applies to a genome on the reverse strand as to one given forward.

Two neighboring matches are joined into one cluster only if the distance between them is similar in
every genome. For a genome on the reverse strand the largest distance was computed with the
forward-strand formula, so an insertion in such a genome did not stop the join.
"""
import random

from conftest import MERS_REF_FNA

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_fasta(path):
    lines = path.read_text().splitlines()
    return lines[0], "".join(lines[1:]).upper()


def mutate(seq, rng, rate):
    seq = list(seq)
    for i in range(len(seq)):
        if seq[i] in "ACGT" and rng.random() < rate:
            seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    return "".join(seq)


def clusters_and_columns(xmfa):
    """Number of LCBs and total alignment columns of an XMFA file."""
    clusters, columns, rows = 0, 0, 0
    for line in xmfa.read_text().splitlines():
        if line.startswith("#"):
            continue
        if line.startswith(">"):
            rows += 1
        elif line.startswith("="):
            clusters += 1
            rows = 0
        elif rows == 1:
            columns += len(line)
    return clusters, columns


def test_insertion_in_a_reverse_strand_genome_splits_the_cluster_as_in_a_forward_one(run_parsnp, tmp_path):
    _, ref = read_fasta(MERS_REF_FNA)
    rng = random.Random(11)
    genomes = [mutate(ref, rng, 0.002) for _ in range(6)]
    # four 200 bp insertions in the first genome, shorter than the maximal cluster distance
    with_insertions = genomes[0]
    for k in reversed(range(4)):
        at = (k + 1) * len(ref) // 5
        with_insertions = with_insertions[:at] + "".join(rng.choice("ACGT") for _ in range(200)) + with_insertions[at:]
    genomes[0] = with_insertions

    result = {}
    for name, flip in (("forward", False), ("flipped", True)):
        d = tmp_path / name
        d.mkdir()
        for i, seq in enumerate(genomes):
            if flip and i == 0:
                seq = seq.translate(COMPLEMENT)[::-1]
            (d / f"g{i}.fna").write_text(f">g{i}\n{seq}\n")
        _, out = run_parsnp("-r", MERS_REF_FNA, "-d", d, "-c", "--skip-phylogeny",
                            outdir=tmp_path / f"out_{name}")
        result[name] = clusters_and_columns(out / "parsnp.xmfa")

    assert result["forward"][0] == 5, result
    assert result["flipped"] == result["forward"], result
