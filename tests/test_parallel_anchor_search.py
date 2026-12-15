"""Regression: the alignment must not depend on the number of threads.

parsnp_core searches the genomes for anchor MUMs in parallel when the reference region is at least
100 kb. MERS (30 kb) never takes that path, so this uses synthetic genomes of 150 kb, half of them
on the reverse strand. Needs a parsnp_core built from this checkout.
"""
import random

N_GENOMES, LENGTH = 8, 150000


def _alignment(out):
    return [l for l in (out / "parsnp.xmfa").read_text().splitlines() if not l.startswith("#")]


def test_alignment_is_the_same_with_one_and_four_threads(run_parsnp, tmp_path):
    rng = random.Random(11)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    (tmp_path / "ref.fna").write_text(f">ref\n{ref}\n")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    complement = str.maketrans("ACGT", "TGCA")
    for i in range(N_GENOMES):
        seq = list(ref)
        for pos in rng.sample(range(LENGTH), LENGTH // 100):
            seq[pos] = rng.choice("ACGT")
        seq = "".join(seq)
        if i % 2:
            seq = seq.translate(complement)[::-1]
        (genomes / f"g{i}.fna").write_text(f">g{i}\n{seq}\n")

    args = ("-r", tmp_path / "ref.fna", "-d", genomes, "-c", "--skip-phylogeny")
    _, out1 = run_parsnp(*args, "-p", 1, outdir=tmp_path / "out1")
    _, out4 = run_parsnp(*args, "-p", 4, outdir=tmp_path / "out4")
    one, four = _alignment(out1), _alignment(out4)
    assert sum(l == "=" for l in one) >= 1
    assert sum(len(l) for l in one if l[0] not in ">=") > N_GENOMES * LENGTH * 0.8, "little was aligned"
    assert one == four
