# Third-Party Notices

ABACUS is distributed under the GNU Lesser General Public License v3.0 (see `LICENSE`).
This repository also incorporates or adapts the following third-party components and test data, whose respective copyright notices and licenses are preserved below and in the individual source files.

---

## 1. GNU C Library (`glibc` 2.36) Math Functions

- **Location**: `source/source_base/libm/{branred.cpp, cexp.cpp, exp.cpp, sincos.cpp}`
- **Upstream**: https://github.com/bminor/glibc/tree/release/2.36/master
- **License**: GNU Lesser General Public License v2.1 or later (`LGPL-2.1-or-later`, copy in `source/source_base/libm/LICENCE`)
- **Copyright**:
  - `branred.cpp`: IBM Accurate Mathematical Library, Copyright (C) 2001-2022 Free Software Foundation, Inc.
  - `cexp.cpp`: Copyright (C) 1997-2022 Free Software Foundation, Inc.
  - `exp.cpp`: Copyright (C) 2018-2022 Free Software Foundation, Inc.
  - `sincos.cpp`: IBM Accurate Mathematical Library (written by International Business Machines Corp.), Copyright (C) 2001-2022 Free Software Foundation, Inc.
- **Modifications**: Wrapped into `ModuleBase::libm` C++ namespace for ABACUS on 2023-01-06.

---

## 2. Faddeeva Package

- **Location**: `source/source_base/math_erf_complex.h`, `source/source_base/math_erf_complex.cpp`
- **Upstream**: http://ab-initio.mit.edu/Faddeeva (Steven G. Johnson)
- **License**: MIT License (`MIT`)
- **Copyright & Notice**:

```text
Copyright (c) 2012 Massachusetts Institute of Technology

Permission is hereby granted, free of charge, to any person obtaining
a copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be
included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
```

---

## 3. SciPy / MINPACK-2 (`dcsrch.f`, `dcstep.f`)

- **Location**: `source/source_base/opt_dcsrch.cpp`
- **Upstream**: https://github.com/scipy/scipy/tree/main/scipy/optimize/minpack2 (originally MINPACK-2 Project, Argonne National Laboratory, Jorge J. More' and David J. Thuente)
- **License**: BSD 3-Clause License (`BSD-3-Clause`)
- **Copyright & Notice**:

```text
Copyright (c) 2001-2002 Enthought, Inc. 2003-2023, SciPy Developers.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

1. Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above
   copyright notice, this list of conditions and the following
   disclaimer in the documentation and/or other materials provided
   with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived
   from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.
```

---

## 4. BLACS Connector Header

- **Location**: `source/source_base/module_external/blacs_connector.h`
- **License**: BSD 3-Clause License (`BSD-3-Clause`)
- **Copyright**: Copyright (c) 2016, Yu Shen (`shenyu@ustc.edu.cn`). Full BSD-3-Clause notice is preserved at the top of `blacs_connector.h`.

---

## 5. Atomic Simulation Environment (`ASE`) — STM Post-Processing

- **Location**: `tools/02_postprocessing/stm/stm.py`
- **Upstream**: https://gitlab.com/ase/ase/-/blob/master/ase/dft/stm.py
- **License**: GNU Lesser General Public License v2.1 or later (`LGPL-2.1-or-later`)
- **Modifications**: Adapted to read ABACUS cube-file LDOS data.

---

## 6. DFT-D3 Parameter Tables (`s-dftd3` and `mctc-lib`)

- **Location**:
  - `source/source_hamilt/module_vdw/data/d3_reference.inc`
  - `source/source_hamilt/module_vdw/data/d3_damping_parameters.inc`
  - `source/source_hamilt/module_vdw/data/d3_method_aliases.inc`
  - Generator: `tools/05_param_generation/generate_d3_data.py`
- **Upstreams & Licenses**:
  - **s-dftd3 v1.5.0** (`c1d5b8d79dbe938431069e9509d704deb1a72d23`, https://github.com/dftd3/simple-dftd3): GNU Lesser General Public License v3.0 or later (`LGPL-3.0-or-later`).
  - **mctc-lib** (`covrad.f90`, `codata2018.f90`, https://github.com/grimme-lab/mctc-lib): Apache License, Version 2.0 (`Apache-2.0`, https://www.apache.org/licenses/LICENSE-2.0).

```text
Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
```

---

## 7. Pseudopotential Test and Example Data

Pseudopotential files under `tests/PP_ORB/`, `examples/`, `interfaces/`, `source/*/test/`, `source/*/unittests/`, and `tools/` are standalone test/example data files (not compiled or linked into the ABACUS binary) and remain governed by the respective licenses embedded in each file header, including:

- **SG15 ONCV Pseudopotential Library**: Copyright 2015 The Regents of the University of California (and 2016 modifications for FR variants), licensed under Creative Commons Attribution-ShareAlike 4.0 International (`CC-BY-SA-4.0`, https://creativecommons.org/licenses/by-sa/4.0/).
- **PseudoDojo / UPF pseudopotentials**: Governed by the license notices stated inside each `.upf`/`.UPF` header.
