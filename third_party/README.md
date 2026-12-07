# third_party/

Download and extraction area of `tools/fetch_cec2017_official.py` and `tools/fetch_cec2014_official.py`.
Everything in this folder except this file is ignored by git: the official CEC2017 and CEC2014 C code and
data are not redistributed in this repository. The fetch scripts download them from the organisers'
repositories (P-N-Suganthan/CEC2017-BoundContrained and P-N-Suganthan/CEC2014 on GitHub) at a fixed
commit and check them against the SHA-256 hashes in `tools/cec2017_official_sha256.json` and
`tools/cec2014_official_sha256.json`.
