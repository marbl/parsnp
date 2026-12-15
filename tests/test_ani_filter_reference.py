"""Regression: --use-ani with a randomly picked reference (-r !), and with no genome passing.

With -r ! parsnp ran FastANI all-vs-all (N^2 comparisons), chose the genome with the most neighbours
and filtered by ANI to that genome, but still aligned to the randomly picked reference. When no
genome passed the filter the run ended in "ValueError: max() arg is an empty sequence".
"""
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA

pytestmark = pytest.mark.skipif(shutil.which("fastANI") is None, reason="fastANI not on PATH")


def test_random_reference_is_compared_one_vs_all_on_mers(run_parsnp):
    _, out = run_parsnp("-r", "!", "-d", MERS_GENOMES, "--use-ani", "-p", 2, "--skip-phylogeny")
    rows = [l.split("\t") for l in (out / "fastANI.tsv").read_text().splitlines()]
    n_genomes = len(list(MERS_GENOMES.glob("*.fna")))
    assert 0 < len(rows) <= n_genomes, "all-vs-all FastANI run"
    targets = {r[1] for r in rows}
    assert len(targets) == 1
    assert targets.pop().endswith(".ref"), "the filter is not relative to the reference that is aligned to"


def test_no_genome_passing_the_ani_filter_exits_cleanly(run_parsnp):
    proc, _ = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "--use-ani", "--min-ani", 101, "-p", 2,
                         "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert "No genome passed the ANI filter" in log
