"""Helpers shared by fetch_cec2017_official.py and fetch_cec2014_official.py (standard library only).

The official CEC C code and data are not redistributed in this repository (no licence is declared in the
organisers' repositories). The fetch scripts download them from the organisers' GitHub repositories at a
fixed commit, check every file against the SHA-256 hashes in tools/cec20*_official_sha256.json (hashes of
the copies used for the reported runs), write the patched copy and build the DLL used by the checks.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import urllib.request

TOOLS = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(TOOLS)
THIRD_PARTY = os.path.join(REPO, "third_party")
ZIG_VERSION = "0.16.0"
ZIG_FLAGS = ["c++", "-shared", "-O2", "-mcpu=baseline", "-ffp-contract=off", "-fno-fast-math", "-w"]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_sums(name: str) -> dict:
    with open(os.path.join(TOOLS, name), encoding="utf-8") as fh:
        return json.load(fh)


def require(cond: bool, msg: str) -> None:
    if not cond:
        sys.exit("STOP: " + msg)


def download(url: str, dest: str, sha256: str) -> None:
    """Download url to dest unless dest already exists with the expected hash; stop on a hash mismatch."""
    if os.path.isfile(dest) and sha256_file(dest) == sha256.lower():
        print(f"[fetch] {os.path.relpath(dest, REPO)} present, SHA-256 OK")
        return
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + ".part"
    print(f"[fetch] downloading {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "fedo-repository-fetch-script"})
    with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh)
    got = sha256_file(tmp)
    if got != sha256.lower():
        os.remove(tmp)
        sys.exit(f"STOP: SHA-256 of the downloaded {os.path.basename(dest)} is {got}, expected {sha256.lower()}")
    os.replace(tmp, dest)
    print(f"[fetch] {os.path.relpath(dest, REPO)}: {os.path.getsize(dest):,} bytes, SHA-256 OK")


def write_checked(path: str, data: bytes, sha256: str, what: str) -> None:
    require(sha256_bytes(data) == sha256.lower(), f"{what}: SHA-256 {sha256_bytes(data)} differs from {sha256}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)
    print(f"[write] {os.path.relpath(path, REPO)} (SHA-256 OK)")


def patch_lf(original: bytes, n_expected: int) -> bytes:
    """'%Lf' -> '%lf' in the fscanf calls (the variables are double; under a GNU long-double ABI '%Lf'
    would write past the buffers). Stops unless exactly n_expected places are found."""
    n = original.count(b'"%Lf"')
    require(n == n_expected, f"expected {n_expected} occurrences of \"%Lf\", found {n}")
    return original.replace(b'"%Lf"', b'"%lf"')


def zig_build(build_dir: str, wrapper: str, out: str) -> None:
    """python -m ziglang c++ -shared -O2 -mcpu=baseline -ffp-contract=off -fno-fast-math -w -o OUT WRAPPER"""
    if os.name != "nt":
        print("[build] skipped: the wrapper includes <windows.h> and exports with __declspec(dllexport); the "
              "reported builds are Windows x86-64 builds (zig 0.16.0). Build on Windows, or adapt the wrapper.")
        return
    try:
        v = subprocess.run([sys.executable, "-m", "ziglang", "version"], capture_output=True, text=True,
                           check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        sys.exit("STOP: zig not available; install it with  pip install -r requirements-optional.txt  (ziglang==0.16.0)")
    if v != ZIG_VERSION:
        print(f"[build] warning: zig {v}; the reported builds used zig {ZIG_VERSION} "
              "(bit-identical values are only expected with the same compiler)")
    cmd = [sys.executable, "-m", "ziglang"] + ZIG_FLAGS + ["-o", out, wrapper]
    print("[build] " + " ".join(cmd[1:]) + f"   (in {os.path.relpath(build_dir, REPO)})")
    subprocess.run(cmd, cwd=build_dir, check=True)
    print(f"[build] {os.path.relpath(os.path.join(build_dir, out), REPO)} written")
