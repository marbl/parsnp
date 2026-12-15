"""Regression: parsnp must not delete files from the directory it is started in.

It removed "outtree" and "parsnpAligner.ini" by relative path at the end of a run. Nothing writes
those files there any more, so the only files this could delete were the user's own.
"""
from conftest import MERS_GENOMES, MERS_REF_FNA


def test_files_in_the_working_directory_survive_a_run_on_mers(run_parsnp, tmp_path):
    cwd = tmp_path / "cwd"
    cwd.mkdir()
    (cwd / "outtree").write_text("my tree\n")
    (cwd / "parsnpAligner.ini").write_text("my settings\n")
    run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, cwd=cwd)
    assert (cwd / "outtree").read_text() == "my tree\n"
    assert (cwd / "parsnpAligner.ini").read_text() == "my settings\n"
    assert sorted(p.name for p in cwd.iterdir()) == ["outtree", "parsnpAligner.ini"]
