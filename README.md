# PC-2044 · Origin of the approximate linear $T_c$–$c/a$ trends in Ce-115 and Pu-115 superconducting alloys

This repository provides a self-contained, reproducible **partial result** for Physics Commons problem **PC-2044** (`PC-002044`).

## Scope

It does **not** solve the full multi-band, dynamical-vertex, DFT+DMFT problem for Ce $4f$ and Pu $5f$ superconductivity (nor resolve whether valence fluctuations or composite pairing contribute in $\mathrm{PuCoGa}_5$). Instead, it delivers:

1. **Zero-dependency C++17 3D anisotropic spin-fluctuation Eliashberg solver** ([`eliashberg_115.cpp`](eliashberg_115.cpp)) implementing Monthoux & Lonzarich, *Phys. Rev. B* **66**, 224504 (2002) [`cond-mat/0207556v1`], Eqs. (2.1)–(2.7), (3.1)–(3.12), and (7.3)–(7.6), with mixed-radix 3D FFT, exact zero-padded Matsubara frequency FFT convolution, chemical-potential bisection to $n = 1.1$, convergence tests ($12^3$–$24^3$, $M=32$–$128$), high-resolution $48^3$ static $\lambda_Z^*, \lambda_d^*$ curves, weak-to-strong coupling sweeps, and a Hertz–Millis constant-damping AFM robustness mode.
2. **Exact certified theorems** (`SymPy 1.14.0` + 80-dps outward-rounded `mpmath.iv` 1.4.1; zero extra packages) stored in [`data/analytic_certificates.json`](data/analytic_certificates.json):
   - **Theorem 1:** Exact closed-form Matsubara spectral integral of M&L Eq. (7.3), removable-singularity limit, positivity/monotonicity, $1/\nu^2$ tail coefficient, and Kramers–Kronig limit.
   - **Theorem 2:** Exact inflection point ($\lambda_* = 1/2$), certified linear-window width & dynamic range (explicitly **conditional** on $T_{\mathrm{sf}}(c/a)$ and $\lambda(c/a)$, with chain-rule curvature decomposition and fixed-$T_{\mathrm{sf}}$ bands), 2D saturation bound, and weak-coupling log-slope amplification $\frac{d\ln T_c}{d(c/a)} = \ln^2(T_{\mathrm{sf}}/T_c)\frac{d\lambda}{d(c/a)}$.
   - **Result 3 (numerical estimate, narrowed from Theorem 3):** Harrison power-law hopping-anisotropy deficit estimates ($\nu \in \{2, 9/2, 7\}$) along both the assumed common path $\alpha_t = \alpha_m$ (across `16^3..32^3`) and the superexchange path $\alpha_m = \alpha_t^2$ (`24^3`), exponential interlayer decay requirement, and Ce-115 vs. Pu-115 slope-ratio decomposition.
   - **Theorem 4:** Exact arithmetic audit of Dix et al. (*PRL* **102**, 197001 (2009), `arXiv:0908.4366v1`) uniaxial-to-hydrostatic relation ($46$ vs. $25\text{ mK/kbar}$) and Table I $\Delta V_{pf} = 0.2\%$ rescaling ($44\text{ K}$).
   - **Theorem 5:** Exact CEF $\Gamma_7$ quadrupole $\langle 3J_z^2 - J(J+1)\rangle = 2(6\alpha^2 - 1)$, Kramers doublet effective moments, and certified non-monotonic sign reversal of $\Delta\alpha^2/\Delta(c/a)$ across $\mathrm{CeRh}_{1-x}\mathrm{Ir}_x\mathrm{In}_5$ and $\mathrm{CeCoIn}_5$.
3. **Statistical reanalysis** of digitized Bauer et al. (*PRL* **93**, 147005 (2004)) Fig. 13 data (reprinted in Stewart 2017, `arXiv:1705.05593v2`) and printed primary-source tables (`data/experimental_datasets.json`): OLS, WLS, exact York (2004) bivariate errors-in-variables regression, exact bivariate EIV linear-vs.-quadratic $\Delta\chi^2$ LRT, all 6 Ce-115 leave-one-out curvature checks, $\Delta\mathrm{AICc}$/$\Delta\mathrm{BIC}$, Cook's distance, deterministic bootstrap CIs, and breakdown audits (`CeRhIn5` pressure non-monotonicity, `PuCoIn5` volume expansion deficit, `CePt2In7`, `NpPd5Al2`).
4. **Primary-source audit** ([`data/primary_sources_audit.json`](data/primary_sources_audit.json)) strictly separated into `checked_by_calculation` and `manual_reading_only` with zero hardcoded `verified`/`confirmed` booleans.
5. **Independent cross-check, manifest integrity & 27 tamper tests** in [`verify.py`](verify.py).

## Files

| Path | Description |
| --- | --- |
| `proof.md` | Full mathematical derivations, C++17 numerical results, statistical reanalysis, and primary-source audit |
| `eliashberg_115.cpp` | Zero-dependency C++17 3D anisotropic spin-fluctuation Eliashberg solver |
| `verify.py` / `verify.sh` | Standalone verification suite (refuses `python3 -O`, checks `manifest.json`, supports `--run-tamper` with 27 tests) |
| `data/eliashberg_benchmarks.json` | Deterministic C++17 solver output |
| `data/analytic_certificates.json` | Exact SymPy + 80-dps `mpmath.iv` certificates and statistical output |
| `data/experimental_datasets.json` | Digitized Fig. 13 data + printed primary-source tables (clearly tagged by provenance) |
| `data/primary_sources_audit.json` | `checked_by_calculation` vs. `manual_reading_only` audit (no hardcoded verdict booleans) |
| `check_output.txt` | Canonical stdout of `bash verify.sh` |
| `manifest.json` | Byte sizes and SHA-256 checksums of all manifested files |
| `log.md` | Research and validation log |
| `trace/events.jsonl` | Redacted `pc-trace/1` research tool trajectory |

No third-party PDFs or `.tex` sources are redistributed in this repository.

## Reproduce

```bash
# 1. Verify shipped C++17 benchmark data, analytic theorems, stats, audit & manifest
bash verify.sh

# 2. Run 27 manifest & semantic tamper rejection tests
bash verify.sh --run-tamper

# 3. Verify python3 -O is refused (expected exit code 2)
python3 -O verify.py

# 4. (Optional) Recompile and rerun the C++17 Eliashberg solver from scratch
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic eliashberg_115.cpp -o /tmp/eliashberg_115
/tmp/eliashberg_115 full /tmp/eliashberg_benchmarks.json
```

Requirements: `Python 3.10+` with `numpy`, `scipy`, `sympy`, `mpmath`; `g++` with C++17 support to rebuild the solver.

## License

Text and data under CC BY 4.0; code under Apache-2.0.
