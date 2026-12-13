"""Regression: parsnp_core must not leave files in the directory it is run from.

It opened "allmums.out" in the current working directory on every alignment and never wrote to it. parsnp
deletes the file at the end of a successful run, so an empty allmums.out was left behind whenever parsnp
failed or was interrupted after the aligner had run. Needs a parsnp_core built from this checkout
(bin/parsnp_core or $PARSNP_CORE); skipped otherwise.
"""
import os
import re
import subprocess

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


def test_parsnp_core_writes_only_to_its_outdir_on_mers(run_parsnp, tmp_path):
    core = _source_built_core()
    if core is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    _, seed = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    cwd = tmp_path / "cwd"
    cwd.mkdir()
    outdir = tmp_path / "core_out"
    outdir.mkdir()
    ini = re.sub(r"(?m)^outdir=.*$", f"outdir={outdir}", (seed / "parsnpAligner.ini").read_text())
    ini_path = tmp_path / "direct.ini"
    ini_path.write_text(ini)
    proc = subprocess.run([core, str(ini_path)], cwd=cwd, capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (outdir / "parsnpAligner.xmfa").stat().st_size > 0
    assert sorted(p.name for p in cwd.iterdir()) == []
