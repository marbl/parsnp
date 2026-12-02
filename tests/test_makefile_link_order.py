"""Regression: libraries must be linked after parsnp_core's objects.

They were in parsnp_core_LDFLAGS, which automake puts before the object files. Linkers that default to
--as-needed (Debian/Ubuntu) then drop libMUSCLE and fail with "undefined reference to muscle::...".
This is a static check of src/Makefile.am; the mers_virus run checks the resulting binary still works.
"""
import re

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO


def _var(text, name):
    m = re.search(rf"(?m)^{name}\s*=(.*)$", text)
    return m.group(1).split() if m else []


def test_libraries_in_ldadd_not_ldflags():
    text = (REPO / "src" / "Makefile.am").read_text()
    ldflags, ldadd = _var(text, "parsnp_core_LDFLAGS"), _var(text, "parsnp_core_LDADD")
    libs = [f for f in ldflags if f.startswith("-l")]
    assert not libs, f"libraries in parsnp_core_LDFLAGS are linked before the objects: {libs}"
    assert "-lMUSCLE-3.7" in ldadd


def test_parsnp_core_aligns_mers(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    assert (out / "parsnp.xmfa").stat().st_size > 0
