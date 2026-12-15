"""Regression: if parsnp_core fails in a non-partitioned run, parsnp must stop there and say so.

The return code of the aligner was ignored. After a crash (e.g. a segfault that leaves a partial
alignment and a normal-looking log) parsnp blamed divergent genomes, carried on, and failed later with an
unrelated message or a traceback.
"""
import os
import stat
import subprocess
import sys

from conftest import MERS_GENOMES, MERS_REF_FNA, PARSNP

FAKE_CORE = """#!/bin/sh
# Stand-in for a crashing parsnp_core: writes a plausible log and a partial alignment, then dies.
outdir=$(sed -n 's/^outdir=//p' "$1")
echo "Total coverage among all sequences: 95.0%" > "$outdir/parsnpAligner.log"
echo "#FormatVersion Mauve" > "$outdir/parsnpAligner.xmfa"
exit 139
"""


def test_aligner_crash_stops_the_run(parsnp_dir, tmp_path):
    fake_dir = tmp_path / "parsnpdir"
    (fake_dir / "bin").mkdir(parents=True)
    for f in ("template.ini", "partition.py", "logger.py", "extend.py"):
        (fake_dir / f).symlink_to((parsnp_dir / f).resolve())
    core = fake_dir / "bin" / "parsnp_core"
    core.write_text(FAKE_CORE)
    core.chmod(core.stat().st_mode | stat.S_IXUSR)
    out = tmp_path / "out"
    # -c skips the MUMi step, so the only parsnp_core call is the alignment.
    proc = subprocess.run(
        [sys.executable, str(PARSNP), "-r", str(MERS_REF_FNA), "-d", str(MERS_GENOMES), "-c", "--no-partition",
         "-p", "2", "-o", str(out), "--fo"],
        env=dict(os.environ, PARSNPDIR=str(fake_dir)), capture_output=True, text=True, timeout=600)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert "parsnp_core failed" in log and "exit code 139" in log
    assert "divergent" not in log   # a crash must not be blamed on the genomes
    assert "Reconstructing core genome phylogeny" not in log
    assert not (out / "parsnp.xmfa").exists()
