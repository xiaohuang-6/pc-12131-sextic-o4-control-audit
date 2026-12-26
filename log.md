# Research and Verification Log — PC-012131

1. **Duplicate check & pre-flight:** Checked `OpenRSI-Foundation/physics-commons` issues for `PC-12131` and `PC-012131`: zero prior submissions (`#4303` is unrelated `PC-4474`).
2. **Primary-source retrieval:** Downloaded and inspected directly from arXiv: `1612.01908v3` (abstract), `2107.12739v2` (LaTeX + `anc/staggered.dat`, `anc/wilson.dat`, `fit_outcome.tex`), `2309.06737v3` (LaTeX), `2501.19251v2` (LaTeX), `2603.09977v3` (LaTeX), and `2603.20099` (LaTeX). Confirmed that `2603.20099`'s draft `\red{...}` note sits inside `\begin{comment}` and therefore excluded it from active catches; recorded 7 verified active verbatim LaTeX catches across `2501.19251v2` and `2107.12739v2`.
3. **Archive compression & manifest:** Losslessly compressed `results_0..3.json` with `gzip -9 -n` (35 MB total across 4 shards, 1,048,576 rows) and recorded SHA-256 hashes of both compressed and decompressed files plus `README.md`, `problem.json`, and `solve.cpp` in `data/archive_manifest.json`. Omitted original Slurm script and raw scheduler logs for privacy.
4. **Caught & fixed during audit:**
   - Replaced `flint.arb.integral` with `flint.acb.integral(...).real` (`python-flint 0.9.0` API) and caught the `x**2 -> nan` quirk for zero-centered `arb` balls (replaced with explicit multiplications).
   - Caught the sign of the midpoint Euler-Maclaurin `|z|^3` kink term via 80-dps Arb: `M_n - I = -(7/480) Δz^4 + O(Δz^6)` (`err/pred = 1.0000000` at both `V=32` and `V=256`).
   - Caught non-JSON `nan` output in `solve_fixed.cpp`'s `print_single_json` for `--mode=legacy` (changed to `null`).
   - Caught insufficient tail coverage of `±6σ` panel clustering at extreme `(a=-0.6, h=0.5, V=4096)` (upgraded to `±5, ±10, ±16σ`), bringing repaired `k4` relative error to `2.012e-11` vs. legacy `7.842e-05`.
   - Caught second-order sign in the `O(4)` Goldstone tail expansion (`3/(2s) - 3/(8s^2)`, verified at `s=20` to `5.02e-05`).
   - Corrected the 3D `O(4)` bootstrap lower bound for $\gamma$ from draft `1.4404` to exact `1.4397` (`Delta_E in [1.64, 1.68]`, `Delta_U in [0.517, 0.521]`).
5. **Verification:** Executed `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` twice consecutively (`byte-identical`, `68s` + `62s`) and `verify.sh --tamper` (`14/14` rejected) on a CPU compute node under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`.
6. **Honest audit nuance:** Inside the archived box (`V <= 256, h <= 0.04`), legacy `k4` formula cancellation is benign (`<= 2.751e-09` vs. factored legacy replay); the true dominant error on near-nodal rows is the `O(Δz^4)` `|z|^3` midpoint kink (`1.297e-05` relative error vs. 80-dps Arb at `V=32, a=-0.073828125, h=0.039455`).
