"""Regression: the MUM search leaked memory in proportion to the size of the reference.

free_CSG released a node's edge array only when the node had more than two edges, but the array is
allocated when the second edge is added, so every two-edge node of every suffix graph leaked; setMums1
never released the per-MUM position arrays or one of its work arrays. On a 400 kb reference that was
15.6 MB per run (about 39 bytes per reference base).

The check needs a leak checker: valgrind, or on macOS `leaks` with a parsnp_core built for the machine's
own architecture. It also needs a parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE).
Skipped otherwise.
"""
import os
import platform
import re
import shutil
import subprocess

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO

# A leak belongs to the MUM search if one of these appears anywhere in its allocation stack. The two
# Aligner methods are the entry points of the search, so this holds however the compiler inlines the
# suffix-graph helpers below them.
MUM_SEARCH = ("setMums1", "setMumi", "INS_EDGE", "find_leaves", "new_CSG", "build_CSG")


def _from_mum_search(leaks):
    """{entry in MUM_SEARCH: leaked blocks} from [(blocks, allocation stack text)]."""
    found = {}
    for blocks, stack in leaks:
        name = next((n for n in MUM_SEARCH if n in stack), None)
        if name:
            found[name] = found.get(name, 0) + blocks
    return found


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


def _valgrind_leaks(core, ini, cwd):
    """[(lost blocks, allocation stack)] from valgrind's definitely-lost records."""
    proc = subprocess.run(["valgrind", "--leak-check=full", "--show-leak-kinds=definite", "--num-callers=30",
                           core, str(ini)], cwd=cwd, capture_output=True, text=True, timeout=3000)
    assert "LEAK SUMMARY" in proc.stderr or "no leaks are possible" in proc.stderr, proc.stderr[-2000:]
    leaks = []
    for record in re.split(r"\n==\d+== *\n", proc.stderr):
        head = re.search(r"in ([\d,]+) blocks are definitely lost", record)
        if head:
            leaks.append((int(head.group(1).replace(",", "")), record))
    return leaks


def _macos_leaks(core, ini, cwd):
    """[(leaked blocks, allocation stack)] from `leaks --atExit`."""
    env = dict(os.environ, MallocStackLogging="1")
    proc = subprocess.run(["leaks", "--atExit", "--", core, str(ini)], cwd=cwd, env=env,
                          capture_output=True, text=True, timeout=3000)
    total = re.search(r"(\d+) leaks? for \d+ total leaked bytes", proc.stdout)
    assert total, proc.stdout[-2000:]
    leaks = []
    for section in proc.stdout.split("STACK OF ")[1:]:
        count = re.match(r"(\d+) INSTANCES? OF", section)
        if count:
            leaks.append((int(count.group(1)), section))
    # the report must account for what it counted, or the parsing above no longer fits its format
    assert (int(total.group(1)) == 0) == (len(leaks) == 0), proc.stdout[-2000:]
    return leaks


def _leak_checker(core):
    if shutil.which("valgrind"):
        return _valgrind_leaks
    if platform.system() == "Darwin" and shutil.which("leaks"):
        # only for a native binary: a translated (Rosetta) one cannot be inspected reliably. Ask the
        # kernel for the hardware, since platform.machine() says x86_64 when Python itself is translated.
        arm = subprocess.run(["sysctl", "-n", "hw.optional.arm64"], capture_output=True, text=True).stdout.strip()
        hardware = "arm64" if arm == "1" else platform.machine()
        archs = subprocess.run(["lipo", "-archs", core], capture_output=True, text=True).stdout.split()
        if hardware in archs:
            return _macos_leaks
    return None


@pytest.mark.parametrize("mode", ["align", "mumi"])
def test_mum_search_releases_its_memory(run_parsnp, tmp_path, mode):
    core = _source_built_core()
    if core is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    check = _leak_checker(core)
    if check is None:
        pytest.skip("needs valgrind, or macOS `leaks` with a native parsnp_core")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:3]:
        shutil.copy(f, genomes / f.name)
    _, seed = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", "--no-partition")
    outdir = tmp_path / "core_out"
    outdir.mkdir()
    ini = re.sub(r"(?m)^outdir=.*$", f"outdir={outdir}", (seed / "parsnpAligner.ini").read_text())
    ini = re.sub(r"(?m)^cores=.*$", "cores=1", ini)
    if mode == "mumi":
        ini = re.sub(r"(?m)^calcmumi=.*$", "calcmumi=1", ini)
    ini_path = tmp_path / "leakcheck.ini"
    ini_path.write_text(ini)

    lost = check(core, ini_path, tmp_path)

    assert (outdir / ("all.mumi" if mode == "mumi" else "parsnpAligner.xmfa")).stat().st_size > 0
    from_mum_search = _from_mum_search(lost)
    assert not from_mum_search, f"blocks leaked by the MUM search: {from_mum_search}"


def test_leak_reports_are_attributed_to_the_mum_search():
    """The attribution must not depend on which helper the compiler left as the direct caller of malloc."""
    macos = "8065 INSTANCES OF 'ROOT LEAK: <malloc in divide>':\n 12 parsnp_core Aligner::setMums1(TRegion, ...) + 4\n"
    valgrind = ("==1== 48 bytes in 3 blocks are definitely lost in loss record 1 of 2\n==1==    at 0x4: malloc\n"
                "==1==    by 0x5: build_CSG (csg.c:80)\n==1==    by 0x6: Aligner::setMumi(TRegion) (parsnp.cpp:1)\n")
    elsewhere = "2 INSTANCES OF 'ROOT LEAK: <malloc in muscle::Foo>':\n 3 parsnp_core muscle::Bar() + 1\n"
    assert _from_mum_search([(8065, macos), (3, valgrind), (2, elsewhere)]) == {"setMums1": 8065, "setMumi": 3}
