"""Regression: a missing dendropy must not silently change the tree.

parsnp midpoint-roots parsnp.tree with dendropy. If dendropy cannot be imported the rerooting was skipped
without a word, so the same data gave a differently rooted tree on different installations.
"""
import os
from io import StringIO

import pytest
from Bio import Phylo

from conftest import MERS_GENOMES, MERS_REF_FNA

WARNING = "dendropy could not be imported"


def test_missing_dendropy_is_reported_on_mers(run_parsnp, tmp_path, monkeypatch):
    blocker = tmp_path / "no_dendropy"
    blocker.mkdir()
    (blocker / "dendropy.py").write_text('raise ImportError("dendropy blocked for this test")\n')
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join(filter(None, [str(blocker), os.environ.get("PYTHONPATH")])))
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--use-fasttree")
    assert WARNING in proc.stdout + proc.stderr
    assert (out / "parsnp.tree").stat().st_size > 0


def test_tree_is_midpoint_rooted_with_dendropy_on_mers(run_parsnp):
    pytest.importorskip("dendropy")
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--use-fasttree")
    assert WARNING not in proc.stdout + proc.stderr
    tree = Phylo.read(StringIO((out / "parsnp.tree").read_text()), "newick")
    # A midpoint-rooted tree has a bifurcating root; FastTree's own output has a trifurcation there.
    assert len(tree.root.clades) == 2
