"""Options that parsnp accepts but ignores must say so instead of silently doing nothing.

-n/--alignment-program, -mmd and the four LCB-extension scoring options are parsed and never read (the
alignment is identical whatever they are set to); -u writes parsnp.unalign only without partitioning; and
-i/--inifile always failed with an unrelated error.
"""
import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA

BASE = ("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-c", "-p", "2", "--skip-phylogeny")


@pytest.mark.parametrize("option", [
    ("-n", "mafft"), ("--alignment-program", "prank"), ("-mmd", "0.2"), ("--extend-ani-cutoff", "0.9"),
    ("--extend-indel-cutoff=10",), ("--match-score", "3"), ("--mismatch-penalty", "-3"), ("--gap-penalty", "-1"),
], ids=lambda o: o[0].split("=")[0])
def test_ignored_option_is_reported(run_parsnp, option):
    proc, out = run_parsnp(*BASE, *option)
    flag = option[0].split("=")[0]
    warning = [l for l in (proc.stdout + proc.stderr).splitlines() if "has no effect and is ignored" in l]
    assert len(warning) == 1 and flag in warning[0], warning
    assert (out / "parsnp.xmfa").stat().st_size > 0


@pytest.mark.parametrize("option, name", [
    (("--alignment-prog", "mafft"), "--alignment-program"),   # abbreviation
    (("-nmafft",), "--alignment-program"),                    # value attached to the short flag
    (("--gap", "-1"), "--gap-penalty"),
    (("--extend-ani", "0.9"), "--extend-ani-cutoff"),
], ids=lambda v: v if isinstance(v, str) else v[0])
def test_ignored_option_is_reported_in_every_spelling(run_parsnp, option, name):
    proc, _ = run_parsnp(*BASE, *option)
    warning = [l for l in (proc.stdout + proc.stderr).splitlines() if "has no effect and is ignored" in l]
    assert len(warning) == 1 and name in warning[0], warning


def test_no_warning_without_the_ignored_options(run_parsnp):
    proc, _ = run_parsnp(*BASE, "-u", "--no-partition")
    assert "has no effect" not in proc.stdout + proc.stderr


def test_unaligned_with_partitioning_is_reported(run_parsnp):
    proc, out = run_parsnp(*BASE, "-u", "--min-partition-size", "10")
    assert not (out / "parsnp.unalign").exists()
    assert "-u/--unaligned has no effect on a partitioned run" in proc.stdout + proc.stderr


def test_unaligned_without_partitioning_still_writes_the_file(run_parsnp):
    _, out = run_parsnp(*BASE, "-u", "--no-partition")
    assert (out / "parsnp.unalign").stat().st_size > 0


def test_inifile_option_fails_with_a_clear_message(run_parsnp, tmp_path):
    ini = tmp_path / "my.ini"
    ini.write_text(";Parsnp configuration File\n")
    proc, _ = run_parsnp(*BASE, "-i", ini, check=False)
    assert proc.returncode == 1
    assert "-i/--inifile is not supported" in proc.stdout + proc.stderr
