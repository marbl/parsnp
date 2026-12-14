"""Regression: parsnp.ggr must contain the tree, so Gingr can show it.

The step that adds the tree was gated on a variable that was never set, so the .ggr had no tree.
The stored tree has the topology of parsnp.tree (harvesttools midpoint-roots it and rescales its
branch lengths to substitutions per reference base).
"""
import subprocess
from io import StringIO

from Bio import Phylo

from conftest import MERS_GENOMES, MERS_REF_FNA


def test_ggr_contains_tree_on_mers(run_parsnp, tmp_path):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--use-fasttree")
    assert (out / "parsnp.tree").stat().st_size > 0
    nwk = tmp_path / "from_ggr.nwk"
    subprocess.run(["harvesttools", "-i", str(out / "parsnp.ggr"), "-N", str(nwk)], check=True,
                   capture_output=True)
    tree = nwk.read_text().strip() if nwk.exists() else ""
    assert tree.startswith("(") and tree.endswith(";"), f"no tree in parsnp.ggr: {tree[:80]!r}"


def _unrooted_splits(newick):
    tree = Phylo.read(StringIO(newick), "newick")
    leaves = frozenset(t.name.strip("'") for t in tree.get_terminals())
    splits = set()
    for clade in tree.get_nonterminals():
        side = frozenset(t.name.strip("'") for t in clade.get_terminals())
        if 1 < len(side) < len(leaves) - 1:
            splits.add(min(side, leaves - side, key=lambda s: (len(s), sorted(s))))
    return leaves, splits


def test_ggr_tree_has_topology_of_parsnp_tree_on_mers(run_parsnp, tmp_path):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--use-fasttree")
    nwk = tmp_path / "from_ggr.nwk"
    subprocess.run(["harvesttools", "-i", str(out / "parsnp.ggr"), "-N", str(nwk)], check=True,
                   capture_output=True)
    assert _unrooted_splits(nwk.read_text()) == _unrooted_splits((out / "parsnp.tree").read_text())


def test_run_succeeds_when_harvesttools_cannot_store_the_tree(run_parsnp, tmp_path):
    """Identical genomes give a tree whose branch lengths are all zero, on which harvesttools'
    midpoint rerooting crashes. Storing the tree is a convenience: the run must still succeed and
    parsnp.ggr must stay readable."""
    import shutil
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for i in range(5):
        shutil.copy(MERS_REF_FNA, genomes / f"copy{i}.fna")
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--use-fasttree", check=False)
    assert proc.returncode == 0, proc.stdout[-1500:] + proc.stderr[-1500:]
    assert (out / "parsnp.xmfa").stat().st_size > 0
    assert not (out / "parsnp.ggr.tree.tmp").exists()
    vcf = tmp_path / "from_ggr.vcf"
    subprocess.run(["harvesttools", "-i", str(out / "parsnp.ggr"), "-V", str(vcf)], check=True, capture_output=True)
    assert vcf.exists()
