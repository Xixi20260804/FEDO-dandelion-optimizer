"""Download, verify, patch and build the official CEC2017 C code (not redistributed in this repository).

Needed only for the implementation checks of Section S1.1. No experiment uses the official C code: the
experiments use the NumPy port code/fedo/cec2017.py, which reads the CEC2017 data files from
$FEDO_CEC2017_DATA, else from opfunu 1.0.1 (cec_based/data_2017, installed by requirements.txt), else from
code/tests/cec17_official_build/input_data.

usage (from the repository root):
  python tools/fetch_cec2017_official.py [--data-from archive|opfunu] [--extractor 7z|unrar|tar] [--no-build]

Steps
 1. download codes.rar of github.com/P-N-Suganthan/CEC2017-BoundContrained at commit 2c54cad2... into
    third_party/cec2017/ and check its SHA-256 (tools/cec2017_official_sha256.json);
 2. extract it with an external RAR extractor (7-Zip, unrar or a libarchive tar; Python cannot read RAR);
 3. check 'codes/C version/cec17_test_func.cpp' and 'main.cpp' against the hashes of the copies used for the
    reported checks and copy them, with readme.txt (as readme_C_version.txt), to code/tests/data/cec2017_official/;
 4. write code/tests/cec17_official_build/cec17_test_func_patched.cpp ('%Lf' -> '%lf' in 5 fscanf calls,
    hash checked);
 5. fill code/tests/cec17_official_build/input_data/ from the archive (default; checked against the parsed-number
    manifest code/tests/data/cec2017_official/input_data_manifest.json) or from opfunu's data_2017
    (--data-from opfunu; byte-identical to the build used for the reported checks, checked file by file);
 6. build cec17.dll there with zig 0.16.0 (pip package ziglang, requirements-optional.txt; Windows x86-64).
Then run, from code/:
  python tests/test_cec2017.py --official-dir "../third_party/cec2017/x/codes/C version/input_data"
  python tests/validate_official_dll.py --out ../results/cec2017_official_check.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch_common import (REPO, THIRD_PARTY, download, load_sums, patch_lf, require, sha256_bytes,  # noqa: E402
                          sha256_file, write_checked, zig_build)

SUMS = load_sums("cec2017_official_sha256.json")
URL = (f"https://raw.githubusercontent.com/P-N-Suganthan/CEC2017-BoundContrained/{SUMS['commit']}/"
       f"{SUMS['archive']}")
DL = os.path.join(THIRD_PARTY, "cec2017")
XDIR = os.path.join(DL, "x")
DATA = os.path.join(REPO, "code", "tests", "data", "cec2017_official")
BUILD = os.path.join(REPO, "code", "tests", "cec17_official_build")


def extract(archive: str, dest: str, which: str | None) -> None:
    os.makedirs(dest, exist_ok=True)
    cands = {"7z": ["7z", "x", "-y", "-o" + dest, archive],
             "unrar": ["unrar", "x", "-o+", archive, dest + os.sep],
             "tar": ["tar", "-xf", archive, "-C", dest]}
    order = [which] if which else ["7z", "unrar", "tar"]
    for name in order:
        exe = shutil.which(cands[name][0])
        if exe is None and name == "7z" and os.name == "nt":
            for base in (os.environ.get("ProgramFiles", ""), os.environ.get("ProgramFiles(x86)", "")):
                p = os.path.join(base, "7-Zip", "7z.exe")
                if base and os.path.isfile(p):
                    exe = p
        if exe is None:
            continue
        r = subprocess.run([exe] + cands[name][1:], capture_output=True, text=True)
        if r.returncode == 0:
            print(f"[extract] {name}: OK")
            return
        print(f"[extract] {name} failed (exit {r.returncode}): {(r.stderr or r.stdout).strip()[:300]}")
    sys.exit("STOP: no RAR extractor worked; install 7-Zip or unrar, or extract "
             f"{os.path.relpath(archive, REPO)} into {os.path.relpath(dest, REPO)} by hand and re-run")


def find_c_version(root: str) -> str:
    for dp, dn, fn in os.walk(root):
        if "cec17_test_func.cpp" in fn and os.path.basename(dp) == "C version":
            return dp
    sys.exit("STOP: 'codes/C version/cec17_test_func.cpp' not found in the extracted archive")


def check_manifest(folder: str) -> None:
    """Parsed-number check of the 328 data files (same definition as tests/test_cec2017.py)."""
    import numpy as np
    man = json.load(open(os.path.join(DATA, "input_data_manifest.json"), encoding="utf-8"))["files"]
    bad = []
    for f, info in man.items():
        p = os.path.join(folder, f)
        if not os.path.isfile(p):
            bad.append((f, "missing"))
            continue
        txt = open(p).read()
        arr = np.array(txt.split(), dtype=np.int64 if f.startswith("shuffle") else np.float64)
        lines = [ln for ln in txt.splitlines() if ln.strip()]
        if (hashlib.sha256(np.ascontiguousarray(arr).tobytes()).hexdigest() != info["sha256_parsed_" + str(arr.dtype)]
                or arr.size != info["n_tokens"] or len(lines) != info["n_lines"]
                or sorted(set(len(ln.split()) for ln in lines)) != info["fields_per_line"]):
            bad.append((f, "content differs"))
    require(not bad, f"input_data differs from the manifest: {bad[:5]}")
    print(f"[check] input_data: {len(man)} files identical to the manifest (parsed numbers, line layout)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-from", choices=["archive", "opfunu"], default="archive")
    ap.add_argument("--extractor", choices=["7z", "unrar", "tar"], default=None)
    ap.add_argument("--no-build", action="store_true")
    a = ap.parse_args()

    archive = os.path.join(DL, SUMS["archive"])
    download(URL, archive, SUMS["archive_sha256"])
    cdir = os.path.join(XDIR, "codes", "C version")
    if not os.path.isfile(os.path.join(cdir, "cec17_test_func.cpp")):
        extract(archive, XDIR, a.extractor)
    cdir = find_c_version(XDIR)

    files = SUMS["files"]
    src = open(os.path.join(cdir, "cec17_test_func.cpp"), "rb").read()
    write_checked(os.path.join(DATA, "cec17_test_func.cpp"), src,
                  files["codes/C version/cec17_test_func.cpp"]["sha256"], "cec17_test_func.cpp")
    write_checked(os.path.join(DATA, "main.cpp"), open(os.path.join(cdir, "main.cpp"), "rb").read(),
                  files["codes/C version/main.cpp"]["sha256"], "main.cpp")
    readme = open(os.path.join(cdir, "readme.txt"), "rb").read()
    if sha256_bytes(readme) != files["codes/C version/readme.txt"]["sha256"]:
        print("[check] warning: readme.txt differs from the stored copy (documentation only)")
    with open(os.path.join(DATA, "readme_C_version.txt"), "wb") as fh:
        fh.write(readme)

    p = SUMS["patch"]
    write_checked(os.path.join(REPO, *p["patched_file"].split("/")), patch_lf(src, len(p["lines"])) + b"\r\n",
                  p["patched_sha256"], "patched C file")

    dst = os.path.join(BUILD, "input_data")
    if os.path.isdir(dst):
        shutil.rmtree(dst)
    if a.data_from == "archive":
        shutil.copytree(os.path.join(cdir, "input_data"), dst)
        check_manifest(dst)
    else:
        import importlib.util
        spec = importlib.util.find_spec("opfunu")
        require(spec is not None, "opfunu is not installed (pip install -r requirements.txt)")
        od = os.path.join(list(spec.submodule_search_locations)[0], "cec_based", "data_2017")
        shutil.copytree(od, dst)
        ref = SUMS["input_data_opfunu_1.0.1"]["files"]
        bad = [f for f in ref if not os.path.isfile(os.path.join(dst, f)) or sha256_file(os.path.join(dst, f)) != ref[f]]
        require(not bad, f"opfunu data_2017 differs from the reported build: {bad[:5]}")
        print(f"[check] input_data: {len(ref)} files byte-identical to the reported build")
        check_manifest(dst)

    if not a.no_build:
        zig_build(BUILD, "cec17_dll.cpp", "cec17.dll")
    print("next (from code/):\n  python tests/test_cec2017.py --official-dir "
          f"\"{os.path.relpath(os.path.join(cdir, 'input_data'), os.path.join(REPO, 'code'))}\"\n"
          "  python tests/validate_official_dll.py --out ../results/cec2017_official_check.json")


if __name__ == "__main__":
    main()
