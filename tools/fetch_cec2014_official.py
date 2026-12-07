"""Download, verify, patch and build the official CEC2014 C code (not redistributed in this repository).

Needed for the CEC2014 implementation check of Section S2 (revision/code/tests_rev/validate_cec2014.py) and to
re-run E12 (official CEC2014 code; revision/code/launch_e12.ps1). The CEC2014 development runs of Section S2
(code/tests/dev_cec2014.py) use opfunu 1.0.1 (pip) and need nothing from here.

usage (from the repository root):
  python tools/fetch_cec2014_official.py [--no-build]

Steps
 1. download cec14-c-code.zip of github.com/P-N-Suganthan/CEC2014 at commit 98488087... into third_party/cec2014/
    and check its SHA-256 (tools/cec2014_official_sha256.json: hashes of the copy used for the reported runs);
 2. extract it there and check every member (363 files: cec14_test_func.cpp, main.cpp, readme.txt and the
    360 files of input_data/);
 3. write revision/code/cec14_official_build/cec14_test_func_patched.cpp ('%Lf' -> '%lf' in 5 fscanf calls;
    the hash must equal that of the copy used for the reported runs);
 4. copy input_data/ to revision/code/cec14_official_build/input_data/ (the DLL opens it relative to the
    working directory; revprob.py and validate_cec2014.py chdir into that folder);
 5. build cec14.dll there with zig 0.16.0 (pip package ziglang, requirements-optional.txt; Windows x86-64).
Then:
  cd revision/code;  python tests_rev/validate_cec2014.py
  E12: powershell -File revision/code/launch_e12.ps1   (or, in revision/code: python revrun.py --blocks E12 --workers 5)
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch_common import (REPO, THIRD_PARTY, download, load_sums, patch_lf, require, sha256_bytes,  # noqa: E402
                          write_checked, zig_build)

SUMS = load_sums("cec2014_official_sha256.json")
URL = f"https://raw.githubusercontent.com/P-N-Suganthan/CEC2014/{SUMS['commit']}/{SUMS['archive']}"
DL = os.path.join(THIRD_PARTY, "cec2014")
BUILD = os.path.join(REPO, "revision", "code", "cec14_official_build")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-build", action="store_true")
    a = ap.parse_args()

    archive = os.path.join(DL, SUMS["archive"])
    download(URL, archive, SUMS["archive_sha256"])
    members = SUMS["members_sha256"]
    with zipfile.ZipFile(archive) as z:
        names = [i.filename for i in z.infolist() if not i.is_dir()]
        require(sorted(names) == sorted(members), "the archive does not hold the expected members")
        data = {}
        for n in names:
            require(not os.path.isabs(n) and ".." not in n.replace("\\", "/").split("/"), f"unsafe member {n}")
            b = z.read(n)
            require(sha256_bytes(b) == members[n], f"member {n}: SHA-256 differs")
            data[n] = b
    for n, b in data.items():  # extracted copy for reference
        p = os.path.join(DL, *n.split("/"))
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "wb") as fh:
            fh.write(b)
    print(f"[check] {len(data)} members extracted to {os.path.relpath(DL, REPO)}, SHA-256 OK")

    p = SUMS["patch"]
    write_checked(os.path.join(REPO, *p["patched_file"].split("/")),
                  patch_lf(data["cec14-c-code/cec14_test_func.cpp"], len(p["lines"])), p["patched_sha256"],
                  "patched C file")

    dst = os.path.join(BUILD, "input_data")
    if os.path.isdir(dst):
        shutil.rmtree(dst)
    os.makedirs(dst)
    k = 0
    for n, b in data.items():
        if n.startswith("cec14-c-code/input_data/"):
            with open(os.path.join(dst, n.split("/")[-1]), "wb") as fh:
                fh.write(b)
            k += 1
    require(k == 360, f"expected 360 data files, wrote {k}")
    print(f"[write] {os.path.relpath(dst, REPO)}: {k} files")

    if not a.no_build:
        zig_build(BUILD, "cec14_dll.cpp", "cec14.dll")
    print("next:\n  cd revision/code\n  python tests_rev/validate_cec2014.py\n"
          "  E12: powershell -File launch_e12.ps1   (or: python revrun.py --blocks E12 --workers 5)")


if __name__ == "__main__":
    main()
