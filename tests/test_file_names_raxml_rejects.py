"""Regression: no tree when a genome file name holds a character RAxML rejects.

The sequence names in the tree are the genome file names, and RAxML stops on a name with whitespace or
one of : , ( ) ; [ ] ' in it ("Illegal character in taxon-name"), which ended the run without
parsnp.tree. RAxML now runs on placeholder names and the real ones are put back into the tree, quoted.
"""
import re
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA

ODD_NAMES = ["my genome (v2).fna", "a:b,c.fna", "it's[1];x.fna"]


def test_alignment_with_plain_names_is_given_to_raxml_as_it_is(parsnp_module, tmp_path):
    aln = tmp_path / "a.mblocks"
    aln.write_text(">ref.fna.ref\nACGT\n>Al-Hasa_1_2013.fna\nACGA\n")
    assert parsnp_module.raxml_safe_alignment(str(aln), str(tmp_path)) == (str(aln), {})


def test_names_are_replaced_and_restored(parsnp_module, tmp_path):
    aln = tmp_path / "a.mblocks"
    aln.write_text(">ref.fna.ref\nACGT\n" + "".join(f">{n}\nACGA\n" for n in ODD_NAMES))
    safe, names = parsnp_module.raxml_safe_alignment(str(aln), str(tmp_path))
    headers = re.findall(r"(?m)^>(.*)$", open(safe).read())
    assert len(set(headers)) == 4 and all(re.fullmatch(r"\w+", h) for h in headers)
    assert [names[h] for h in headers] == ["ref.fna.ref"] + ODD_NAMES
    assert open(safe).read().count("ACGA") == 3

    tree = tmp_path / "t.nwk"
    tree.write_text("((%s:0.1,%s:0.2):0.05,%s:0.3,%s:0.1);\n" % tuple(headers))
    parsnp_module.restore_tree_names(str(tree), names)
    assert tree.read_text() == ("(('ref.fna.ref':0.1,'my genome (v2).fna':0.2):0.05,'a:b,c.fna':0.3,"
                                "'it''s[1];x.fna':0.1);\n")


def test_tree_with_such_file_names_on_mers(run_parsnp, tmp_path):
    if shutil.which("raxmlHPC-PTHREADS") is None:
        pytest.skip("raxmlHPC-PTHREADS not on PATH")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    originals = sorted(MERS_GENOMES.glob("*.fna"))[:6]
    for f, name in zip(originals, ODD_NAMES + [f.name for f in originals[3:]]):
        shutil.copy(f, genomes / name)
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2)
    assert "Traceback" not in proc.stdout + proc.stderr
    tree = (out / "parsnp.tree").read_text()
    assert "parsnpTaxon" not in tree
    for name in ODD_NAMES:
        assert "'" + name.replace("'", "''") + "'" in tree
    for f in originals[3:]:
        assert f.name in tree
