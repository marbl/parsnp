"""Shared fixtures for the parsnp regression tests (run on examples/mers_virus)."""
import importlib.machinery
import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
PARSNP = REPO / "parsnp"
MERS = REPO / "examples" / "mers_virus"
MERS_GENOMES = MERS / "genomes"
MERS_REF_FNA = MERS / "ref" / "England1.fna"
MERS_REF_GBK = MERS / "ref" / "England1.gbk"


def _find_parsnp_core():
    """$PARSNP_CORE if set, else parsnp_core from this checkout if built, else an installed parsnp's copy."""
    if os.environ.get("PARSNP_CORE"):
        core = Path(os.environ["PARSNP_CORE"])
        if not (core.is_file() and os.access(core, os.X_OK)):
            # never fall back silently: the caller asked for this binary to be tested
            raise pytest.UsageError(f"PARSNP_CORE={core} is not an executable file")
        return core
    candidates = [REPO / "bin" / "parsnp_core"]
    installed = shutil.which("parsnp")
    if installed:
        candidates.append(Path(installed).resolve().parent / "bin" / "parsnp_core")
    for c in candidates:
        if c.is_file() and os.access(c, os.X_OK):
            return c
    return None


@pytest.fixture(scope="session")
def parsnp_dir(tmp_path_factory):
    """A PARSNPDIR holding this checkout's python sources/template and a parsnp_core binary."""
    core = _find_parsnp_core()
    if core is None:
        pytest.skip("parsnp_core not found (build it, or set PARSNP_CORE)")
    if shutil.which("harvesttools") is None:
        pytest.skip("harvesttools not on PATH")
    d = tmp_path_factory.mktemp("parsnpdir")
    (d / "bin").mkdir()
    (d / "bin" / "parsnp_core").symlink_to(core)
    for f in ("template.ini", "partition.py", "logger.py", "extend.py"):
        (d / f).symlink_to(REPO / f)
    return d


@pytest.fixture
def run_parsnp(parsnp_dir, tmp_path):
    """Run the parsnp script of this checkout; returns (CompletedProcess, output_dir)."""
    def _run(*args, outdir=None, check=True, cwd=None):
        out = Path(outdir) if outdir else tmp_path / "out"
        cmd = [sys.executable, str(PARSNP), "-o", str(out), "--fo", *map(str, args)]
        env = dict(os.environ, PARSNPDIR=str(parsnp_dir))
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=900, cwd=cwd)
        if check and proc.returncode != 0:
            raise AssertionError(
                f"parsnp exited {proc.returncode}\nCMD: {' '.join(cmd)}\n"
                f"STDOUT:\n{proc.stdout[-4000:]}\nSTDERR:\n{proc.stderr[-4000:]}")
        return proc, out
    return _run


@pytest.fixture(scope="session")
def parsnp_module():
    """The parsnp script imported as a module (its main body is under __main__)."""
    loader = importlib.machinery.SourceFileLoader("parsnp_script", str(PARSNP))
    spec = importlib.util.spec_from_loader("parsnp_script", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(REPO))
    loader.exec_module(mod)
    return mod


def read_fasta(path):
    """[(header, seq)] of a FASTA file."""
    recs, hdr, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(seq)))
                hdr, seq = line[1:], []
            elif line:
                seq.append(line.strip())
    if hdr is not None:
        recs.append((hdr, "".join(seq)))
    return recs
