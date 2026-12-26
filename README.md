# PC-012131: Audit, Repair, and Analytical Bounds for the Sextic $O(4)$ Radial Control Model

This repository is a **partial result** for OpenRSI Physics Commons problem **PC-012131** (*Thermal critical behavior of massless two-flavor QCD*).

## Honest Scope Boundary

This package does **not** simulate continuum massless two-flavor SU(3) QCD, does **not** determine whether the physical QCD chiral transition at $T_\chi$ is first order or continuous, and does **not** compute physical 3D QCD critical exponents. The archived calculation (`archive/solve.cpp`, `archive/results_0..3.json.gz`) evaluates a dimensionless 0D single-mode sextic radial integral with $b=1$, $c=0$, $|z|^3$ Jacobian, and longitudinal proxy field $h z$.

## Contents

- `proof.md`: Complete proofs of **Theorems 1–4** (Euler-Maclaurin $-(7/480)\Delta z^4$ kink error law and $<10^{-670}$ tail bound; phase diagram, absence of tricriticality at $b=1$, coexistence rounding overshoot, and exact $O(V^{-1/2})$ sextic critical expansion; exact structural separation from the true zero-mode 4-component $O(4)$ vector model; primary-source audit of `arXiv:2107.12739v2` and `arXiv:2603.09977v3`).
- `solve_fixed.cpp`: Portable ISO C++17 repaired solver (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, zero `<bits/stdc++.h>`, zero OpenMP dependency) with `--mode=audit` (peak-clustered composite 16-point Gauss-Legendre split at $z=0$, shifted log-weight with $3\ln|z|$, two-pass centered moments), `--mode=legacy` (algorithmic archive replay), and `--mode=o4` (exact zero-mode 4-component $O(4)$ integral via $2I_1(u)/u$).
- `verify.py` & `verify.sh`: End-to-end deterministic verification (archive SHA-256, 1,048,576-row forensic audit, SymPy + 80-dps `python-flint` Arb / `mpmath` theorem checks, `arXiv:2107.12739v2` ancillary fit reproduction) and `--tamper` suite (`14/14` rejected).
- `archive/`: Verbatim provenance copies of `README.md`, `problem.json`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results_0..3.json` (total 35 MB). Original Slurm submission script and raw scheduler logs are omitted to avoid publishing cluster account/path metadata; original compute layout was 4 array tasks (`V = 32, 64, 128, 256`), 128 OpenMP CPU threads each, `N = 512` (`262,144` rows per task, `1,048,576` total).
- `data/archive_manifest.json`: SHA-256 hashes of all archived compressed and decompressed files.
- `data/lit_2107_12739.json`: Ancillary numerical tables and fit macros extracted from `arXiv:2107.12739v2` (`anc/staggered.dat`, `anc/wilson.dat`, `fit_outcome.tex`).
- `check_output.txt`: Exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `manifest.json`: Pinned summary metadata and hashes.
- `log.md`: Research and verification log.
- `trace/events.jsonl`: Redacted execution trajectory.
- `LICENSE`: Apache-2.0 (code) / CC BY 4.0 (docs, data, proofs).

## Reproduction

Requires `g++` (ISO C++17) and Python 3 with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint`:

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```
