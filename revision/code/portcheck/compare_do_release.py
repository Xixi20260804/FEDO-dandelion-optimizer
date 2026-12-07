"""Compare DO.m and initialization.m of the File Exchange release 1.0.5 of the Dandelion Optimizer with the
GitHub mirror copy that the port check of Section S1.2 used (text only; nothing is executed).

Sources (neither is included in this repository):
  FX_DIR      folder Dandelion-Optimizer/ of dandelion_optimizer-1.0.5.mltbx, MATLAB Central File Exchange
              #114680, version 1.0.5 (a .mltbx file is a zip package; the folder is fsroot/Dandelion-Optimizer/)
  MIRROR_DIR  DO.m and initialization.m of github.com/Demas-George/Algorithms-matlab-python,
              "Sources(MATLAB)/Dandelion-Optimizer (DO)/Dandelion-Optimizer/" (git blobs f50b2d81 and 85b2b4d4)

usage: python compare_do_release.py FX_DIR MIRROR_DIR
Result of 2026-12-07: out/do_release_compare.txt (identical apart from line endings).
"""
import difflib
import hashlib
import os
import sys

fx, mir = sys.argv[1], sys.argv[2]
for name in ("DO.m", "initialization.m"):
    a = open(os.path.join(mir, name), "rb").read()
    b = open(os.path.join(fx, name), "rb").read()
    print("=" * 60, name)
    print("mirror bytes", len(a), "CRLF" if b"\r\n" in a else "LF",
          "git-blob", hashlib.sha1(b"blob %d\0" % len(a) + a).hexdigest()[:8],
          "| 1.0.5 bytes", len(b), "CRLF" if b"\r\n" in b else "LF",
          "git-blob", hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()[:8])
    na = a.replace(b"\r\n", b"\n").decode("utf-8", "replace")
    nb = b.replace(b"\r\n", b"\n").decode("utf-8", "replace")
    print("identical after line-ending normalisation:", na == nb)
    print("identical after also stripping trailing whitespace per line:",
          [l.rstrip() for l in na.split("\n")] == [l.rstrip() for l in nb.split("\n")])
    for line in difflib.unified_diff(na.split("\n"), nb.split("\n"), "mirror", "FX 1.0.5", lineterm="", n=1):
        print(repr(line) if line.strip() != line.rstrip() else line)
