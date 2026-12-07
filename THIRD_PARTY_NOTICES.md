# Third-party material

The licences of this repository (MIT for the code, `LICENSE`; CC BY 4.0 for the results, `LICENSE-DATA.md`)
cover the authors' own material. This file lists the third-party
sources that the code follows or uses, and what is and is not included. Licence statuses are those found in
the source repositories when they were checked (December 2026); they are given for information only.

## 1. Not included (downloaded by the fetch scripts)

| Material | Source | Licence declared | Handling |
|---|---|---|---|
| Official CEC2017 bound-constrained C code (`cec17_test_func.cpp`, `main.cpp`, readme) and its `input_data/` | github.com/P-N-Suganthan/CEC2017-BoundContrained, commit 2c54cad22f015e803edb09ea86d4c961f5bab644, `codes.rar` | none found | `tools/fetch_cec2017_official.py` downloads, checks (SHA-256), patches and builds it; used only for the checks of Section S1.1 |
| Official CEC2014 C code and its `input_data/` | github.com/P-N-Suganthan/CEC2014, commit 98488087d590c29aaded9978ccfe2a356d10dd63, `cec14-c-code.zip` | none found | `tools/fetch_cec2014_official.py`; used for the check of Section S2 and the E12 runs |
| DLLs built from the official code (`cec17.dll`, `cec14.dll`) | built locally | derived from the above | rebuilt by the fetch scripts (zig 0.16.0) |
| CEC2017 data files used at run time | opfunu 1.0.1 (`cec_based/data_2017`), installed by pip | opfunu: GPL-3.0 | dependency, not included |
| Figure-QA helpers (`check_text_occlusion.py`; `audit_panel_alignment.py` and `audit_figure_collisions.py` of the nature-figure skill of the nature-skills collection, Apache-2.0) | see `tools/figure_qa/README.md` | as stated | not included |

The benchmark definitions are cited in the paper.

## 2. Included: the authors' code written from third-party sources

The files below were written by the authors. They follow published papers and the code released with them
(the original source files are not included); the module docstrings give the details and the deviations.
The literal transcriptions (`cec2017_c_port.py`, `do_matlab.py`, `rbmo_matlab.py`, `cpo_matlab.py`,
`check_literal_gwo_woa_hho.py`, `equivalence_coa_sboa_bka.py`) follow the original statements line by line
and exist only to check the ports.

| File(s) | Follows | Licence of the followed code as found |
|---|---|---|
| `code/fedo/cec2017.py` (NumPy port), `code/tests/cec2017_c_port.py` (literal scalar transliteration used for the S1.1 check) | official CEC2017 C code (section 1) | none found |
| `code/fedo/algorithms/do.py`; `revision/code/portcheck/do_matlab.py` (literal transcription used for the S1.2 port check) | DO, Zhao et al., Eng. Appl. Artif. Intell. 2022, 114, 105075; DO.m, MATLAB Central File Exchange #114680, read from the GitHub mirror Demas-George/Algorithms-matlab-python; DO.m and initialization.m of File Exchange release 1.0.5 are identical to the mirror copies apart from line endings (`revision/code/portcheck/compare_do_release.py`) | BSD-3-Clause (`license.txt` of File Exchange release 1.0.5; notice in section 4) |
| `code/fedo/algorithms/gwo.py`, `woa.py`; `code/tests/check_literal_gwo_woa_hho.py` | GWO (Mirjalili et al. 2014) and WOA (Mirjalili and Lewis 2016): github.com/alimirjalili/GWO and /WOA | none found |
| `code/fedo/algorithms/hho.py` (and the HHO part of `check_literal_gwo_woa_hho.py`) | HHO, Heidari et al. 2019: github.com/aliasgharheidaricom/Harris-Hawks-Optimization-Algorithm-and-Applications | MIT |
| `code/fedo/algorithms/coa.py` (and `code/tests/equivalence_coa_sboa_bka.py`) | COA, Jia et al. 2023: github.com/rao12138/COA-s-code (commit 730b1e0) | BSD-3-Clause |
| `code/fedo/algorithms/sboa.py`, `bka.py` (and `equivalence_coa_sboa_bka.py`) | SBOA, Fu et al. 2024 (File Exchange #164456); BKA, Wang et al. 2024 (File Exchange #161401) | not checked |
| `code/fedo/algorithms/rbmo.py`; `revision/code/portcheck/rbmo_matlab.py` | RBMO, Fu et al. 2024; RBMO.m as published in github.com/Pro-cai/SR-ICEEMDAN-NCRBMO-AELM (third-party repository); cross-checked against Food_storage.m and initialization.m in github.com/Tongwen147/Tongwen147 | Apache-2.0 (Pro-cai repository); Tongwen147 repository: licence not checked |
| `code/fedo/algorithms/cpo.py`; `revision/code/portcheck/cpo_matlab.py` | CPO, Abdel-Basset et al. 2024: github.com/NourElDmerdash/CPO | none found |
| `code/fedo/algorithms/mdo.py`, `rwdo.py`; `revision/code/blind/*` | mDO (Izci et al. 2025) and RW-DO (Eker 2025): papers only (no code released) | - |
| `code/fedo/algorithms/lshade.py`, `jso.py` | L-SHADE (Tanabe and Fukunaga 2014) and jSO (Brest et al. 2017): the authors' C++ competition codes | not checked |
| `code/fedo/algorithms/cmaes.py` | thin wrapper around pycma (`cma` 4.5.0, pip) | pycma: BSD-3-Clause (dependency) |
| `code/tests/cec17_official_build/cec17_dll.cpp`, `revision/code/cec14_official_build/cec14_dll.cpp` | 8-line wrappers that declare the globals of the official `main.cpp` and include the patched official file at build time | - |
| `code/tests/data/cec2017_official/input_data_manifest.json`, `tools/cec20*_official_sha256.json` | hashes of the official files and of their parsed numbers (no content) | - |

Full references of the algorithms are in the module docstrings and in the reference list of the paper.

## 3. Dependencies (installed by pip, not included)

numpy, scipy, numba, llvmlite, cma (pycma), opfunu (GPL-3.0), matplotlib and their dependencies
(`requirements.txt`); optional: ziglang (zig compiler) and pymupdf (AGPL-3.0)
(`requirements-optional.txt`). Their own licences apply.

## 4. Licence notice of the DO code followed by `do.py` and `do_matlab.py`

From `license.txt` of the Dandelion Optimizer, MATLAB Central File Exchange #114680, release 1.0.5:

```
Copyright (c) 2022, Zhao
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution

* Neither the name of  nor the names of its
  contributors may be used to endorse or promote products derived from this
  software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```
