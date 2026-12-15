"""Regression: a missing optional dependency must be reported, not end in a traceback.

Without pyspoa a partitioned run died with an ImportError traceback after genome filtering, and
without mash or fastANI the --use-mash/--use-ani run failed in the middle with "command failed".
"""
import os
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA


def test_partitioned_run_without_pyspoa_says_what_to_do(run_parsnp, tmp_path, monkeypatch):
    stub = tmp_path / "stub"
    stub.mkdir()
    (stub / "spoa.py").write_text("raise ImportError('pyspoa is not installed (test stub)')\n")
    monkeypatch.setenv("PYTHONPATH", str(stub) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    proc, _ = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-c", "-p", 2, "--min-partition-size", 10,
                         "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert "pyspoa" in log and "--no-partition" in log

    # ...and the run it points to works without pyspoa
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-c", "-p", 2, "--no-partition",
                        "--skip-phylogeny")
    assert (out / "parsnp.xmfa").stat().st_size > 0


@pytest.mark.parametrize("option, exe", [("--use-ani", "fastANI"), ("--use-mash", "mash")])
def test_missing_filter_program_is_reported_at_startup(run_parsnp, tmp_path, monkeypatch, option, exe):
    # A PATH with the programs every run needs and nothing else
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for needed in ("harvesttools", "raxmlHPC-PTHREADS", "FastTree", "FastTreeMP", "fasttree"):
        found = shutil.which(needed)
        if found and not os.path.lexists(bindir / needed):   # FastTree/fasttree are one name on macOS
            (bindir / needed).symlink_to(found)
    monkeypatch.setenv("PATH", str(bindir))
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, option, "-p", 2, check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert f"{exe} not in system path" in log and option in log
    assert not out.exists(), "the run started"
