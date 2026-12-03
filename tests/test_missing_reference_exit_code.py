"""Regression: a run that cannot start because no reference/query was given must not exit 0.

parsnp logged "No seqs provided, yet required. exit!" as CRITICAL and then exited with status 0, so
pipelines treated the run as a success.
"""
from conftest import MERS_GENOMES


def test_no_reference_or_query_exits_nonzero(run_parsnp):
    proc, out = run_parsnp("-d", MERS_GENOMES, "-p", 2, check=False)
    assert "No reference (-r or -g) or query (-q)" in proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert not (out / "parsnp.xmfa").exists()
