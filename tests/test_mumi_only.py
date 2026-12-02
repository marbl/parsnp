"""Regression: -M/--mumi_only reports a MUMi distance for every genome and then stops.

It used to write only the recruited genomes, did nothing at all with -c (#36), and silently ran a full
alignment when combined with --use-ani/--use-mash.
"""
from conftest import MERS_GENOMES, MERS_REF_FNA

N_MERS = len(list(MERS_GENOMES.glob("*.fna")))


def _rows(out):
    lst = out / "config" / "recruited_genomes.lst"
    assert lst.exists(), "no MUMi report written"
    lines = lst.read_text().splitlines()
    assert lines[0] == "#file,mumi_distance,recruited"
    return [l.split(",") for l in lines[1:]]


def test_mumi_only_reports_all_genomes_on_mers(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-M", "-p", 2)
    rows = _rows(out)
    assert len(rows) == N_MERS
    assert all(r[2] in ("yes", "no") and 0.0 <= float(r[1]) <= 1.0 for r in rows)
    assert not (out / "parsnp.xmfa").exists()


def test_mumi_only_with_curated_on_mers(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-M", "-c", "-p", 2)
    assert len(_rows(out)) == N_MERS
    assert not (out / "parsnp.xmfa").exists()


def test_mumi_only_rejects_ani(run_parsnp):
    proc, _ = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-M", "--use-ani", "-p", 2, check=False)
    assert proc.returncode == 1
    assert "cannot be combined" in proc.stdout + proc.stderr
