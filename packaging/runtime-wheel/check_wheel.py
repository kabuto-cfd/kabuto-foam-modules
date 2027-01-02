#!/usr/bin/env python3
# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
"""check_wheel.py <wheel> <version> <commit> <openfoam14 folder> [--final]: what has to be in the wheel before it may go to PyPI, where a file can never be
replaced: the name and the size PyPI takes, the full texts of both licences, whose work it is, and where its source is. And what must not be
in it: a program or library that is neither OpenFOAM-14's own file, unchanged, nor Scotch's, nor one of this repository's;
something else would bring a licence of its own.
--final, for the wheel that is uploaded: its page no longer calls itself a draft."""
import re
import sys
import zipfile
from pathlib import Path

LIMIT = 100_000_000   # PyPI's for one file (it says 100 MB)


def main():
    wheel, version, commit, openfoam = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
    wrong = []

    def ask(ok, what):
        print(("ok     " if ok else "WRONG  ") + what)
        if not ok:
            wrong.append(what)

    ask(wheel.name == f"kabuto_cfd_runtime-{version}-py3-none-manylinux_2_38_x86_64.whl", f"the name: {wheel.name}")
    size = wheel.stat().st_size
    ask(size < LIMIT, f"the size: {size / 1e6:.1f} MB")
    with zipfile.ZipFile(wheel) as z:
        ask(z.testzip() is None, "the archive can be read")
        names = set(z.namelist())
        ask(len(names) == len(z.namelist()), "no file twice")

        def text(name):
            return z.read(name).decode("utf-8", "replace") if name in names else ""

        root = "kabuto_runtime/openfoam/"
        gpl = text(root + "COPYING")
        ask("Version 3, 29 June 2007" in gpl and "END OF TERMS AND CONDITIONS" in gpl, "the text of the GPL, version 3")
        cecill = text(root + "scotch-CeCILL-C_V1-en.txt")
        ask("Article 13" in cecill and len(cecill) > 15000, "the text of CeCILL-C, not a pointer to it")
        sources = text(root + "SOURCES.txt")
        ask("A modified work" in sources and re.search(r"by Kabuto CFD on 20\d\d-\d\d-\d\d", sources), "said to be a modified work, with a date")
        ask(re.fullmatch(r"[0-9a-f]{40}", commit) and f"/tree/{commit}" in sources, f"the commit it was built from: {commit}")
        ask("OpenFOAM-14-20261008-source.tar.gz" in sources, "where OpenFOAM's source is")
        ask("Scotch" in sources and "CeCILL-C" in sources, "where Scotch's source is")
        meta = text(f"kabuto_cfd_runtime-{version}.dist-info/METADATA")
        ask(f"\nVersion: {version}\n" in meta, f"the version: {version}")
        ask("not approved or endorsed by OpenCFD Limited" in meta, "OpenCFD's disclaimer on the page")
        own = {}   # OpenFOAM-14's programs and libraries, and Scotch's: the files by their names
        for f in openfoam.glob("platforms/*/**/*"):
            if f.is_file() and f.parent.name != "obj":
                own.setdefault(f.name, []).append(f)
        for f in openfoam.glob("thirdparty/platforms/*/**/libscotch*"):
            if f.is_file():
                own.setdefault(f.name, []).append(f)
        info = f"kabuto_cfd_runtime-{version}.dist-info/"
        foreign = sorted(n for n in names if not n.startswith(("kabuto_runtime/", info)))
        addon_lib_re = re.compile(r"lib(?:kabuto\w+|monolithic\w+Solver|diffusionExchangeSolver)\.so")
        addon_bins = {"prepMonolithicCHT"}
        for n in sorted(names):
            data = z.read(n)
            if data[:4] != b"\x7fELF" and not re.search(r"\.(so|a)(\.|$)", n):
                continue
            last = n.rsplit("/", 1)[1]
            if n.startswith(root + "lib/") and addon_lib_re.fullmatch(last):
                continue
            if n.startswith(root + "bin/") and last in addon_bins:
                continue
            if not (n.startswith(root) and any(f.read_bytes() == data for f in own.get(last, []))):
                foreign.append(n)
        ask(not foreign, "every program and library is OpenFOAM-14's or Scotch's own file, or an add-on" + (f", but {', '.join(foreign)}" if foreign else ""))
        if "--final" in sys.argv[5:]:
            ask("draft" not in meta and "Not on PyPI yet" not in meta, "the page does not call itself a draft, or not on PyPI yet")
        addons = sorted(n.rsplit("/", 1)[1] for n in names if n.startswith(root + "lib/") and addon_lib_re.fullmatch(n.rsplit("/", 1)[1]))
        ask(len(addons) == 8, f"the add-on libraries: {', '.join(addons)}")
        found_bins = sorted(n.rsplit("/", 1)[1] for n in names if n.startswith(root + "bin/") and n.rsplit("/", 1)[1] in addon_bins)
        ask(set(found_bins) == addon_bins, f"the add-on programs: {', '.join(found_bins)}")
    if wrong:
        sys.exit(f"{len(wrong)} wrong: nothing may be uploaded")


if __name__ == "__main__":
    main()
