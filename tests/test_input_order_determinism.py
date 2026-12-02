"""Regression: results must not depend on the order input genomes are listed or returned by listdir.

The random reference (-r !) was picked from the inputs in the order given, and -d directories were read
in os.listdir order, which is filesystem-dependent, so the same data gave different references (and so
different SNPs/trees) on different machines (#46, #99, #112).
"""
import argparse

from conftest import MERS_GENOMES


def _picked_ref(out):
    refs = [p.name for p in out.glob("*.ref")]
    assert len(refs) == 1, refs
    return refs[0]


def test_random_reference_independent_of_input_order_on_mers(run_parsnp, tmp_path):
    files = sorted(MERS_GENOMES.glob("*.fna"))
    _, out_fwd = run_parsnp("-r", "!", "-d", *files, "-p", 2, "--skip-phylogeny", outdir=tmp_path / "fwd")
    _, out_rev = run_parsnp("-r", "!", "-d", *reversed(files), "-p", 2, "--skip-phylogeny",
                            outdir=tmp_path / "rev")
    assert _picked_ref(out_fwd) == _picked_ref(out_rev)


def test_directory_inputs_are_sorted(parsnp_module, monkeypatch):
    real_listdir = parsnp_module.os.listdir
    monkeypatch.setattr(parsnp_module.os, "listdir", lambda p: list(reversed(sorted(real_listdir(p)))))
    args = argparse.Namespace(sequences=[str(MERS_GENOMES)], validate_input=False)
    files = parsnp_module.process_input_files(args, [str(MERS_GENOMES)])
    assert files == sorted(files)


def test_random_reference_is_never_a_stray_file(run_parsnp, tmp_path):
    """-r ! drew from every file in the directory, so .DS_Store could be picked as the reference."""
    import shutil
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:3]:
        shutil.copy(f, genomes / f.name)
    (genomes / ".DS_Store").write_bytes(b"\x00\x00\x00\x01Bud1\x00\xff\xfe")
    proc, out = run_parsnp("-r", "!", "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 0 and "Traceback" not in log, log[-1500:]
    assert (out / "parsnp.xmfa").stat().st_size > 0
