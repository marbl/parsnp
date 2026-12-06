"""Regression: parsnp_core must never be configured with more than 64 threads.

libMUSCLE keeps per-thread state in fixed arrays of 64 slots, so `-p 96` / `-p 128` used to make
parsnp_core abort or corrupt memory.
"""
import re

from conftest import MERS_GENOMES, MERS_REF_FNA


def _cores(ini_path):
    m = re.search(r"(?m)^cores=(\d+)\s*$", ini_path.read_text())
    assert m, f"no cores= line in {ini_path}"
    return int(m.group(1))


def test_threads_capped_at_64_on_mers(run_parsnp):
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 128, "--skip-phylogeny")
    inis = list(out.rglob("*.ini"))
    assert inis, "no parsnp_core config written"
    for ini in inis:
        if "cores=" in ini.read_text():
            assert _cores(ini) <= 64, f"{ini} asks parsnp_core for {_cores(ini)} threads"
    assert "at most 64 threads" in proc.stdout + proc.stderr
    assert (out / "parsnp.xmfa").stat().st_size > 0


def test_threads_below_cap_unchanged(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    assert _cores(out / "parsnpAligner.ini") == 2


def _source_built_core():
    """parsnp_core built from this checkout: $PARSNP_CORE, or bin/parsnp_core in the repo. None otherwise."""
    import os
    from conftest import REPO
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


def test_parsnp_core_clamps_cores_from_ini(run_parsnp, tmp_path):
    """parsnp_core itself must clamp cores > 64 (hand-written ini files bypass the Python-side cap).

    Without the clamp a 128-thread run overflows libMUSCLE's 64 thread slots: observed as a segfault or
    "*** ERROR *** Invalid alpha" on MERS. Needs a parsnp_core built from this checkout, so it is skipped
    when only an installed (older) binary is available.
    """
    import subprocess
    import pytest
    core = _source_built_core()
    if core is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    _, seed = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    work = tmp_path / "direct"
    work.mkdir()
    ini = (seed / "parsnpAligner.ini").read_text()
    ini = re.sub(r"(?m)^cores=.*$", "cores=128", ini)
    ini = re.sub(r"(?m)^outdir=.*$", f"outdir={work}", ini)
    (work / "big.ini").write_text(ini)
    proc = subprocess.run([core, "big.ini"], cwd=work, capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "exceeds the 64 threads supported by libMUSCLE" in proc.stderr
    assert (work / "parsnpAligner.xmfa").stat().st_size > 0
