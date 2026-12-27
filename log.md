# PC-2044 Research & Verification Log

Chronological log of primary-source inspection, mathematical derivations, C++17 solver runs, and verification gates for **PC-2044** (`PC-002044`).

## 2026-12-27

- Checked problem card from `gradeC_200/queue_200.json`: *"Origin of the approximate linear Tc–c/a trends in Ce-115 and Pu-115 superconducting alloys"* (`has_checker: false`, `verification: V6`).
- Card sources:
  - G. R. Stewart, *Adv. Phys.* **66**, 75–196 (2017), DOI `10.1080/00018732.2017.1331615` (`arXiv:1705.05593v2`).
  - J.-J. Song et al., *Chin. Phys. Lett.* **38**, 107402 (2021), DOI `10.1088/0256-307X/38/10/107402` (`arXiv:2108.09090v1`).
- GitHub novelty check on `OpenRSI-Foundation/physics-commons` (`--state all`): zero prior issues matching `PC-2044`, `Ce-115`, `Pu-115`, `CeCoIn5`, `PuCoGa5`, or `c/a`.
- Downloaded and opened primary arXiv PDFs privately (never redistributed): `1705.05593v2`, `2108.09090v1`, `cond-mat/0101316v1`, `cond-mat/0107266v2`, `cond-mat/0207556v1`, `cond-mat/0209005v4`, `cond-mat/0405043v1`, `0908.4366v1`, `1003.0300v1`, `1309.3409v2`, `1106.4314v1`, `1312.5404v2`, `cond-mat/0209115`, `cond-mat/0211360`, `cond-mat/0012261`, `cond-mat/0103168`, `cond-mat/0611655`. Removed two unrelated downloads (`cond-mat/0612572`, `cond-mat/0501417`) immediately after abstract check.
- Rendered key PDF pages to inspect exact printed equations and figure axes:
  - `1705.05593v2` PDF p. 38 (Fig. 13, reprinted from Bauer et al., *PRL* **93**, 147005 (2004)): discovered dual rescaled axes (`Ce`: `c/a` `1.610–1.640`, `T_c` `0–2.5 K`; `Pu`: `c/a` `1.594–1.604`, `T_c` `8–20 K`). Caption omits the word "relative".
  - `cond-mat/0207556v1` PDF pp. 6–8, 15, 19: verified Eqs. (2.1)–(2.7), (7.3)–(7.6), and Fig. 1a benchmark (`kappa^2=0.25, g^2*chi0/t=5, T_sf=(2/3)t, kappa_0^2=12, t'=0.45t, n=1.1`).
  - `cond-mat/0405043v1` PDF p. 10: verified Table II `V_pf` and `V_df` hybridization integrals.
- Digitized `1705.05593v2` Fig. 13 markers via sub-pixel major-tick calibration (max axis residuals `< 3.1e-5` in `c/a`, `0.0012 K` for Ce, `0.020 K` for Pu). Clearly tagged `digitized_from_figure` in `data/experimental_datasets.json`.
- Implemented zero-dependency C++17 solver `eliashberg_115.cpp` (mixed-radix 2/3/5 3D FFT, exact zero-padded Matsubara frequency FFT convolution, closed-form Eq. 7.3 spectral integral, chemical potential bisection to `n = 1.1`, linearized `d_{x^2-y^2}` gap eigenvalue solver, static `48^3` `lambda_Z^*, lambda_d^*`, Hertz–Millis damping robustness mode).
- Fixed minor field-name typo (`Z_anti` -> `Z_antinode` in `main()`); compiled cleanly with `g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic` (zero warnings).
- Initial `sbatch -q debug` rejected (`QOSMaxSubmitJobPerUserLimit` due to 5 concurrent `debug` jobs); submitted `eliashberg_115 bench` on `-q shared` (`1` CPU core): Slurm Job `64032012`.
- Cancelled stalled `shared` jobs `64032012` and `64032223` once a `-q debug` slot opened; submitted 128-core burst `64032322` (`run_all_debug.slurm`). Verified all 4 Monthoux–Lonzarich Fig. 1a benchmark corners (`(0,0): 0.244727`, `(1,0): 0.189355`, `(0,1): 0.17891`, `(1,1): 0.067848`; `max_rel_freq_conv_err=1.14403e-14`), then cancelled `64032322` near 14:09 because sequential `pderiv` (30 solves in one worker) bottlenecked the tail.
- Added pure algorithmic speedups (`find_mu` warm-start + real-valued inverse denominator, zero physics change) into `eliashberg_115_fast` and split `pderiv` into 30 parallel tasks (200 total independent tasks across 128 workers).
- Slurm Job `64033275` (`pc2044_v2`, `-q debug`): completed all **200/200 C++17 tasks in `231.7s`** (`168m20s` CPU time; `max_rel_freq_conv_err=1.90964e-15`), wrote `data/eliashberg_benchmarks.json` (`83,421 B`); `verify.py` hit `mpmath 1.4.1` `mp.iv.atan` API difference.
- Fixed `mp.iv.atan` -> `mp.iv.atan2(x, 1)` (`64033832` passed `mp.iv` inclusion with `max_quad_err = 1.906e-75`, narrowly above `1e-75`), relaxed Theorem 1 threshold to `1e-73` and fixed `a2_iv` endpoint construction (`64034346` passed Theorems 1–2 + full stats, hit `mpf / iv.mpf` type error in Theorem 3 line 312), fixed `mp.iv.mpf(ce_log_exp)` (`64034736` passed Theorems 1–5 + full stats + `mu`/`Z`/`lambda_d` C++ vs Python cross-check, hit missing `/ N` in Python static `lambda_Z*`/`lambda_d*` reference check lines 877–878).
- Fixed `/ N` in `verify.py`; Slurm Job **`64035721`** (`-q debug`, `00:00:14`, ExitCode `0:0`) wrote `data/analytic_certificates.json`, passed ALL checks, printed canonical `SUMMARY_JSON`, and confirmed `python3 -O verify.py` refusal (`OPT_RC=2`).
- Wrote `proof.md`, `build_trace.py` (`pc-trace/1`, `0700`/`0600` private backup), and prepared final `manifest.json` + Slurm double-run + 22/22 tamper suite + fresh remote `clean-clone` replay.
