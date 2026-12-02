"""Regression: a core alignment without SNPs must not be sent to the tree builder.

With no unfiltered core SNPs parsnp.snps.mblocks has headers but no columns. parsnp ran RAxML/FastTree on
it anyway and produced a meaningless star tree, or an unhelpful error from the tree builder (#124, #49).
It now skips the phylogeny with a warning; the alignment outputs are still complete.
"""
import shutil

from conftest import MERS_REF_FNA


def test_identical_genomes_skip_phylogeny(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for i in range(4):
        shutil.copy(MERS_REF_FNA, genomes / f"England1_copy{i}.fna")
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--use-fasttree")
    log = proc.stdout + proc.stderr
    assert "no unfiltered SNPs" in log
    assert "newick format tree is missing" not in log
    assert not (out / "parsnp.tree").exists()
    assert (out / "parsnp.xmfa").stat().st_size > 0
    assert (out / "parsnp.ggr").stat().st_size > 0
