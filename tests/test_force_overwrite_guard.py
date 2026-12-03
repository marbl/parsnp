"""--fo/--force-overwrite must only delete directories that parsnp wrote (or that are empty)."""
from conftest import MERS_GENOMES, MERS_REF_FNA

ARGS = ("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", "2", "--skip-phylogeny")


def test_force_overwrite_refuses_a_directory_parsnp_did_not_write(run_parsnp, tmp_path):
    precious = tmp_path / "my_data"
    precious.mkdir()
    (precious / "thesis.txt").write_text("do not delete\n")
    (precious / "sub").mkdir()
    (precious / "sub" / "notes.txt").write_text("nor this\n")

    proc, _ = run_parsnp(*ARGS, outdir=precious, check=False)   # fixture passes --fo

    assert (precious / "thesis.txt").read_text() == "do not delete\n"
    assert (precious / "sub" / "notes.txt").exists()
    assert proc.returncode == 1
    assert "Refusing to overwrite" in proc.stdout + proc.stderr


def test_force_overwrite_still_replaces_a_previous_parsnp_run(run_parsnp, tmp_path):
    out = tmp_path / "out"
    run_parsnp(*ARGS, outdir=out)
    (out / "parsnp.tree").write_text("left over from an earlier run\n")

    run_parsnp(*ARGS, outdir=out)

    assert not (out / "parsnp.tree").exists()   # --skip-phylogeny: the whole directory was replaced
    assert (out / "parsnp.xmfa").stat().st_size > 0


def test_force_overwrite_accepts_an_empty_directory(run_parsnp, tmp_path):
    out = tmp_path / "empty"
    out.mkdir()
    run_parsnp(*ARGS, outdir=out)
    assert (out / "parsnp.xmfa").stat().st_size > 0


def _fake_run(path):
    """The layout of a Parsnp output directory, without running parsnp."""
    path.mkdir()
    (path / "config").mkdir()
    (path / "log").mkdir()
    (path / "parsnp.xmfa").write_text("#FormatVersion Parsnp v1.1\n")
    (path / "parsnp.ggr").write_text("x")
    return path


def test_guard_accepts_run_layouts(parsnp_module, tmp_path):
    assert parsnp_module.overwrite_refusal(str(_fake_run(tmp_path / "run"))) is None
    old = tmp_path / "old_version"
    old.mkdir()
    for name in ("parsnp.xmfa", "parsnp.ggr", "parsnp.tree", "parsnpAligner.log", "England1.fna.ref"):
        (old / name).write_text("x")
    assert parsnp_module.overwrite_refusal(str(old)) is None


def test_guard_refuses_a_run_directory_that_also_holds_other_files(parsnp_module, tmp_path):
    run = _fake_run(tmp_path / "run")
    (run / "thesis.txt").write_text("do not delete\n")
    assert "thesis.txt" in parsnp_module.overwrite_refusal(str(run))


def test_guard_refuses_a_project_that_merely_has_config_and_log(parsnp_module, tmp_path):
    project = tmp_path / "project"
    project.mkdir()
    for d in ("config", "log", "src"):
        (project / d).mkdir()
    assert "src" in parsnp_module.overwrite_refusal(str(project))


def test_guard_refuses_a_symlink_with_or_without_trailing_slash(parsnp_module, tmp_path):
    run = _fake_run(tmp_path / "run")
    link = tmp_path / "link"
    link.symlink_to(run, target_is_directory=True)
    assert "symbolic link" in parsnp_module.overwrite_refusal(str(link))
    assert "symbolic link" in parsnp_module.overwrite_refusal(str(link) + "/")


def test_guard_refuses_the_working_directory_under_another_spelling(parsnp_module, tmp_path, monkeypatch):
    run = _fake_run(tmp_path / "Run")
    monkeypatch.chdir(run / "log")
    assert "working directory" in parsnp_module.overwrite_refusal(str(run))
    other_case = tmp_path / "run"
    if other_case.exists():   # case-insensitive file system
        assert "working directory" in parsnp_module.overwrite_refusal(str(other_case))


def test_guard_refuses_a_directory_that_holds_an_input(parsnp_module, tmp_path):
    run = _fake_run(tmp_path / "run")
    (run / "tmp").mkdir()
    genome = run / "tmp" / "g.fna"
    genome.write_text(">g\nACGT\n")
    assert "input" in parsnp_module.overwrite_refusal(str(run), [str(genome)])
    assert parsnp_module.overwrite_refusal(str(run), [str(tmp_path / "elsewhere.fna")]) is None


def test_force_overwrite_does_not_delete_inputs_inside_the_output_directory(run_parsnp, tmp_path):
    import shutil
    out = _fake_run(tmp_path / "out")
    shutil.copytree(MERS_GENOMES, out / "tmp")
    n = len(list((out / "tmp").iterdir()))
    proc, _ = run_parsnp("-r", MERS_REF_FNA, "-d", out / "tmp", "-p", "2", "--skip-phylogeny", outdir=out, check=False)
    assert proc.returncode == 1
    assert "Refusing to overwrite" in proc.stdout + proc.stderr
    assert len(list((out / "tmp").iterdir())) == n
