# Origin of the Approximate Linear $T_c$–$c/a$ Trends in Ce-115 and Pu-115 Superconducting Alloys (Partial Result, Rev-1)

**Problem:** Physics Commons **PC-2044** (`PC-002044`, open, `has_checker: false`)  
**Claim status:** **Partial result** (Revision 1 addressing all review points on convergence, Estimate 3 scope/bounds, Theorem 2 conditionality, and bivariate errors-in-variables curvature significance)  
**Primary card sources:** G. R. Stewart, *Adv. Phys.* **66**, 75–196 (2017), DOI `10.1080/00018732.2017.1331615` (`arXiv:1705.05593v2`); J.-J. Song *et al.*, *Chin. Phys. Lett.* **38**, 107402 (2021), DOI `10.1088/0256-307X/38/10/107402` (`arXiv:2108.09090v1`).

---

## 0. Scope and Executive Summary

This work does **not** solve the full multi-band, dynamical-vertex, DFT+DMFT problem for Ce $4f$ and Pu $5f$ pairing (nor resolve whether valence fluctuations or composite pairing supersede spin fluctuations in $\mathrm{PuCoGa}_5$). Those questions remain explicitly open in the literature (e.g., Stewart 2017, Sec. 4.3.1, citing Sarrao & Thompson 2007).

Instead, this partial result resolves the quantitative structure and physical limits of the empirical linear $T_c$–$c/a$ correlations across five machine-verified pillars:

1. **Exact spectral-integral theorem (Theorem 1):** Closed-form evaluation, removable-singularity limit, positivity/monotonicity, $1/\nu^2$ tail coefficient, and Kramers–Kronig limit for Monthoux & Lonzarich (*Phys. Rev. B* **66**, 224504 (2002), `cond-mat/0207556v1`) Eq. (7.3), certified via `SymPy 1.14.0` and 80-dps `mpmath.iv` (max quadrature error $1.91 \times 10^{-75}$).
2. **Zero-dependency C++17 3D anisotropic spin-fluctuation Eliashberg solver (`eliashberg_115.cpp`):** Exact mixed-radix 3D FFT + zero-padded Matsubara frequency FFT convolution (direct $O(M^2)$ error $1.91 \times 10^{-15}$; independent Python/`numpy` $8^3, M=16$ cross-check to $4.31 \times 10^{-12}$ on $\lambda_d$, $4.64 \times 10^{-11}$ on $\mu$, and $4.23 \times 10^{-16}$ on static $\lambda_d^*$). Reproduces all four corners of Monthoux & Lonzarich Fig. 1a (`2D`: $0.2447$ vs. $\sim 0.25$; `3D`: $0.0678$ vs. $\sim 0.07$; enhancement $3.607\times$). In Rev-1, **all $168/168$** sweep transitions (`8` series $\times$ `21` uniform $\alpha$ points, step $0.05$) are successfully bracketed and converged (`T_lo = 0.003`, `n_mats_cap = 512`, `sigma_diff <= 2e-5`, `eig_resid <= 2e-5`). Dedicated $16^3$–$32^3$, $M=64$–$256$ convergence matrices quantify both Matsubara convergence ($1.09\%$ at $32^3$ weak coupling $\alpha=0.80$, $6.21\%$ at $32^3$ Hertz–Millis $\alpha=1.00$) and persistent low-$T$ discrete Fermi-surface shell oscillations ($O(10\%$–$50\%)$ in 3D when $T_c/T_{\mathrm{sf}} \lesssim 0.04$).
3. **Conditional inflection-window & amplification theorem (Theorem 2):** For $T_c(\lambda) = T_{\mathrm{sf}} e^{-1/\lambda}$, the unique inflection point lies at $\lambda_* = 1/2$ ($T_c/T_{\mathrm{sf}} = e^{-2} \approx 0.135335$), surrounded by a $5\%$-error tangent window spanning a **$6.332\times$ dynamic range in $T_c$** ($T_c/T_{\mathrm{sf}} \in [0.0413, 0.2616]$) in $\lambda$-space. In physical $c/a$-space this window holds **conditionally** on $T_{\mathrm{sf}}(c/a)$ remaining nearly constant (requiring fixed $T_{\mathrm{sf}} \in [8.78, 9.46]\text{ K}$ for digitized Ce-115 or $[70.85, 207.88]\text{ K}$ for Pu-115) and $\lambda(c/a)$ varying approximately linearly with $c/a$. Weak coupling amplifies the logarithmic slope as $d\ln T_c / d\lambda = \ln^2(T_{\mathrm{sf}}/T_c)$ ($8.97$–$21.21$ at $T_c/T_{\mathrm{sf}} = 0.05$–$0.01$).
4. **Numerical hopping-anisotropy deficit estimate & Pu/Ce slope ratio (Result 3, narrowed from "Theorem 3"):** Along the assumed common anisotropy path $\alpha_t = \alpha_m = \alpha$ (checked against the physically motivated superexchange path $\alpha_m = \alpha_t^2$), combining exact analytic Harrison derivatives $|d\alpha/d(c/a)| = \nu(a/c)^{\nu+1}$ ($\nu \in \{2, 9/2, 7\}$) with multi-grid C++17 Eliashberg secant estimates yields deficits of **`124×`** ($pp$), **`448×`** ($fp$), and **`2723×`** ($ff$) locally on $24^3$ at Ce-115's Harrison values, and **`43.1×`** ($pp$), **`64.2×`** ($fp$), and **`138.6×`** ($ff$) even against the conservative global benchmark envelope ($3.2289$ on $20^3, M=128$ across $[0.70, 1.00]$; superexchange path $24^3$ global max $2.6930$ gives $51.6\times, 77.0\times, 166.1\times$). This is strictly a **numerical estimate** (not a rigorous theorem or certified bound), because discrete $k$-mesh derivatives near $\alpha = 1$ depend on resolution.
5. **Statistical reanalysis, CEF non-monotonicity, and primary-source catches (Theorems 4–5):** Sub-pixel calibration of Bauer *et al.* (*PRL* **93**, 147005 (2004)) Fig. 13 (reprinted in Stewart 2017, PDF p. 38) proves the caption's claim *"along with the same slope"* omits *"relative"*: the absolute slope $dT_c/d(c/a)$ is **$13.70\times$ steeper** in Pu-115 ($1021.10\text{ K}$ vs. $74.54\text{ K}$ OLS; $13.83\times$ by York EIV), whereas the logarithmic slope matches within **$1.21\times$** ($78.42$ vs. $65.05$). In Rev-1, exact **bivariate** EIV linear-vs.-quadratic tests show the apparent OLS concavity on the five-point Ce-115 subset excluding $\mathrm{CeCo}_{0.5}\mathrm{Ir}_{0.5}\mathrm{In}_5$ ($p_{\mathrm{OLS}} = 0.00146$) drops to **$\Delta\chi^2 = 2.2050$ ($p_{\mathrm{LRT}} = 0.1376$)** once both coordinate errors are included — the data alone do **not** statistically detect saturation, which is instead supported by higher-$c/a$ compounds ($\mathrm{CePt}_2\mathrm{In}_7$, $\mathrm{NpPd}_5\mathrm{Al}_2$) and the finite 2D Eliashberg ceiling. Certified interval bounds also establish the sign reversal of CEF $\Gamma_7$ $\Delta\alpha^2/\Delta(c/a)$ and reproduce Dix *et al.* (2009) Table I.

---

## 1. Theorem 1 — Exact Spectral Integral of Monthoux & Lonzarich Eq. (7.3)

From Monthoux & Lonzarich (`cond-mat/0207556v1`, *PRB* **66**, 224504 (2002)), Eqs. (2.1)–(2.7) and (7.3):

$$\epsilon_{\mathbf{p}} = -2t(\cos p_x + \cos p_y + \alpha_t \cos p_z) - 4t'(\cos p_x \cos p_y + \alpha_t \cos p_x \cos p_z + \alpha_t \cos p_y \cos p_z)$$

$$\chi(\mathbf{q}, \omega) = \frac{\chi_0 \kappa_0^2}{\kappa^2 + \hat{q}^2 - i\omega/\eta(\hat{q})}, \qquad \hat{q}_\pm^2 = (4 + 2\alpha_m) \pm 2(\cos q_x + \cos q_y + \alpha_m \cos q_z)$$

with $t' = 0.45t$, $n = 1.1$, $\kappa_0^2 = 12$, $T_{\mathrm{sf}} = \frac{2}{3}t$, and for the nearly AFM metal $\hat{q}^2 = \hat{q}_+^2$, $\eta(\hat{q}) = T_{\mathrm{sf}}\hat{q}_-$ (Eq. 2.7; note $\hat{q}_-$ vanishes at $\mathbf{q} = 0$, whereas standard Hertz–Millis AFM damping takes $\eta = T_{\mathrm{sf}}$ near $\mathbf{Q}$).

With the sharp spectral cutoff $\operatorname{Im}\chi(\mathbf{q}, \omega) = 0$ for $|\omega| \ge \omega_0 = \eta(\hat{q})\kappa_0^2$ (p. 15), set $A = \kappa^2 + \hat{q}^2 > 0$, $u = \omega/\eta$, $u_0 = \kappa_0^2 > 0$, and $w = |\nu_n|/\eta \ge 0$. Then Eq. (7.3) reduces identically to:

$$\frac{\chi(\mathbf{q}, i\nu_n)}{\chi_0 \kappa_0^2} = \frac{2}{\pi} \int_0^{u_0} \frac{u^2\,du}{(A^2 + u^2)(w^2 + u^2)} = \frac{2}{\pi(w^2 - A^2)} \left[ w \arctan\!\left(\frac{u_0}{w}\right) - A \arctan\!\left(\frac{u_0}{A}\right) \right].$$

**Machine-verified properties (`SymPy 1.14.0` + 80-dps `mpmath.iv`):**
- **Partial-fraction identity residual:** `0`.
- **Antiderivative derivative residual:** `0`.
- **Static limit ($w \to 0^+$):** $\frac{2}{\pi A}\arctan(u_0/A)$, recovering the Kramers–Kronig limit $1/A$ as $u_0 \to \infty$ (relative error $1.432 \times 10^{-30}$ at $u_0 = 10^{30}$).
- **Removable singularity ($w \to A$):** $\frac{1}{\pi A}\left[\arctan(u_0/A) - \frac{Au_0}{A^2 + u_0^2}\right]$ (exact symbolic limit verified).
- **High-frequency tail ($w \to \infty$):** $\frac{2}{\pi w^2}\left[u_0 - A\arctan(u_0/A)\right] + O(w^{-4})$ (relative error $5.978 \times 10^{-19}$ at $w = 10^{10}$).
- **Outward-rounded 80-dps quadrature agreement:** Across 5 test points spanning $w = 0$, $w = A = 0.25$, near-singularity $w = 0.2500001$, intermediate $(A, w) = (2.25, 0.9)$, and tail $(8.25, 30.0)$, the maximum relative error versus `mp.quad` is **$1.906 \times 10^{-75}$**, with strict positivity and strict monotonic decay in $w$ confirmed.

Sample certified intervals (factoring out $\chi_0 \kappa_0^2$, $u_0 = 12$):
- $(A, w) = (0.25, 0.0)$: `3.9469560256007984425`
- $(A, w) = (0.25, 0.25)$: `1.9469632969075744012`
- $(A, w) = (2.25, 0.9)$: `0.26511467404686932875`
- $(A, w) = (8.25, 30.0)$: `0.0026208913161387813116`

---

## 2. Zero-Dependency C++17 3D Anisotropic Eliashberg Solver

`eliashberg_115.cpp` solves M&L Eqs. (7.4)–(7.6) directly on the Matsubara axis without Pao–Bickers frequency coarse-graining, using a self-contained mixed-radix (2/3/5) 3D FFT, exact zero-padded 1D Matsubara frequency FFT convolution, normal-state chemical potential bisection maintaining $n = 1.1$ identically, and power iteration for the leading $d_{x^2-y^2}$ singlet gap eigenvalue $\Lambda(T) = 1 \implies T = T_c$, alongside high-resolution $48^3$ static $\lambda_Z^*, \lambda_d^*$ (Eqs. 3.1–3.12). In Rev-1, `n_mats_cap` was raised to `512` (so $2\pi M T \ge \omega_{\mathrm{cut}} = 10$ down to $T = 0.0031$), iteration caps were raised to `sigma_maxit = 120, eig_maxit = 160`, and the weak/Hertz–Millis lower brackets were lowered to `T_lo = 0.003`.

### 2.1 Verification & Convergence

- **Frequency-FFT vs. direct $O(M^2)$ sum:** max relative error `1.90964e-15`.
- **Independent Python/`numpy` cross-check (`8×8×8, M=16, α_t=α_m=0.25, T=0.15t`):**
  - $|\Delta\mu| = 4.644 \times 10^{-11}$
  - $|\Delta Z_{\mathrm{node}}| = 1.515 \times 10^{-11}$, $|\Delta Z_{\mathrm{anti}}| = 2.341 \times 10^{-12}$
  - $|\Delta \lambda_d| = 4.308 \times 10^{-12}$
  - $|\Delta \lambda_Z^*| = 1.943 \times 10^{-16}$, $|\Delta \lambda_d^*| = 4.233 \times 10^{-16}$
- **Benchmark grid & Matsubara convergence ($\kappa^2 = 0.25, g^2\chi_0/t = 5.0$):**
  - **2D (`0, 0`):** `12^3, M=32`: $0.24535$; `16^3, M=32`: $0.24499$; `16^3, M=64`: $0.24466$; `16^3, M=128`: $0.24461$; `24^3, M=32`: $0.24517$; `24^3, M=64`: $0.24484$ (Matsubara diff `0.02%`, grid diff `0.21%`).
  - **Intermediate (`0.2, 0.2`):** `16^3, M=32`: $0.22713$; `16^3, M=64`: $0.22666$; `24^3, M=32`: $0.22714$; `24^3, M=64`: $0.22669$.
  - **3D (`1, 1`):** `16^3, M=32`: $0.06938$; `16^3, M=64`: $0.06738$; `16^3, M=128`: $0.06705$; `24^3, M=32`: $0.06865$; `24^3, M=64`: $0.06447$; `20^3, M=128`: $0.05077$; `32^3, M=64`: $0.05996$.

### 2.2 Benchmark Against Monthoux & Lonzarich Fig. 1a & Fig. 3

| $(\alpha_t, \alpha_m)$ | $T_c/T_{\mathrm{sf}}$ (C++17, `16^3`) | $\lambda_d^*/\lambda_Z^*$ (`48^3`) | M&L Fig. 1a (`cond-mat/0207556v1`, p. 19) |
| --- | --- | --- | --- |
| `(0, 0)` (quasi-2D) | `0.2447` | `0.7091` | $\sim 0.25$ |
| `(1, 0)` (3D e⁻, 2D spin) | `0.1894` | `0.3472` (`16^3`) | $\sim 0.18$ |
| `(0, 1)` (2D e⁻, 3D spin) | `0.1789` | `0.4176` (`16^3`) | $\sim 0.17$ |
| `(1, 1)` (isotropic 3D) | `0.0678` | `0.3697` | $\sim 0.07$ |

The 2D-to-3D ratio is **$3.607\times$** at benchmark coupling (`16^3`, $\kappa^2=0.25, g^2\chi_0/t=5.0$); on `24^3, M=64` it is `3.798x`, and on `32^3, M=64` (`24^3` 2D / `32^3` 3D) `4.083x`, reflecting residual 3D momentum-mesh sensitivity even at strong coupling.

### 2.3 Rebracketed Sweeps (`168/168` Found) & Low-$T$ Convergence Study

All 8 sweeps on a uniform $\alpha \in [0, 1]$ grid (step `0.05`, `21` points each, **`168/168` `found=True`**, zero failed transitions, every point converged with `sigma_diff <= 2e-5` and `eig_resid <= 2e-5`) are stored in `data/eliashberg_benchmarks.json`:

| $\kappa^2$ | $g^2\chi_0/t$ | Damping | $T_c(\alpha=0)/T_{\mathrm{sf}}$ | $T_c(\alpha=1)/T_{\mathrm{sf}}$ (`16^3`) | 2D/3D (`16^3`) | Max secant (`16^3`, $\Delta\alpha=0.05$) | Interval |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `0.25` | `2.5` | M&L Eq. (2.7) | `0.1749` | `0.0208` | `8.42×`\* | `19.1059`\* | `[0.75, 0.80]` |
| `0.25` | `3.5` | M&L Eq. (2.7) | `0.2097` | `0.0388` | `5.41×` | `3.5232` | `[0.70, 0.75]` |
| `0.25` | `5.0` | M&L Eq. (2.7) | `0.2447` | `0.0678` | `3.61×` | `2.2235` | `[0.95, 1.00]` |
| `0.50` | `5.0` | M&L Eq. (2.7) | `0.2356` | `0.0513` | `4.59×` | `2.8442` | `[0.70, 0.75]` |
| `0.50` | `10.0` | M&L Eq. (2.7) | `0.3043` | `0.1227` | `2.48×` | `1.6589` | `[0.95, 1.00]` |
| `1.00` | `10.0` | M&L Eq. (2.7) | `0.2828` | `0.0900` | `3.14×` | `2.0928` | `[0.95, 1.00]` |
| `0.25` | `5.0` | Hertz–Millis ($\eta = T_{\mathrm{sf}}$) | `0.1140` | `0.0213` | `5.36×`\* | `4.8824`\* | `[0.90, 0.95]` |
| `0.50` | `10.0` | Hertz–Millis ($\eta = T_{\mathrm{sf}}$) | `0.1389` | `0.0400` | `3.47×` | `2.3610` | `[0.95, 1.00]` |

\*Starred low-$T_c$ 3D values on `16^3` are **not momentum-converged** (see matrices below). In particular, the two previously unbracketed transitions are now fully bracketed and tested over $N_x \in \{16, 20, 24, 32\}$ and $M \in \{64, 128, 256\}$ (`rev1_convergence_and_paths`):

**Weak coupling ($\kappa^2=0.25, g^2\chi_0/t=2.5$, M&L Eq. 2.7, $\alpha = 0.80$) — $T_c/T_{\mathrm{sf}}$:**

| Grid $N_x^3$ | $M = 64$ | $M = 128$ | $M = 256$ | $M=128 \to 256$ rel. diff |
| --- | --- | --- | --- | --- |
| `16^3` | `0.018928` | `0.013327` | `0.010383` | `28.4%` |
| `20^3` | `0.027505` | `0.024817` | `0.023410` | `6.0%` |
| `24^3` | `0.034323` | `0.032384` | `0.031641` | `2.3%` |
| `32^3` | `0.029958` | `0.028676` | `0.028367` | **`1.09%`** |

**Hertz–Millis ($\kappa^2=0.25, g^2\chi_0/t=5.0, \eta = T_{\mathrm{sf}}, \alpha = 1.00$) — $T_c/T_{\mathrm{sf}}$:**

| Grid $N_x^3$ | $M = 64$ | $M = 128$ | $M = 256$ | $M=128 \to 256$ rel. diff |
| --- | --- | --- | --- | --- |
| `16^3` | `0.020569` | `0.021494` | `0.022184` | `3.1%` |
| `20^3` | `0.016998` | `0.015251` | `0.013800` | `10.5%` |
| `24^3` | `0.026050` | `0.024746` | `0.024244` | `2.1%` |
| `32^3` | `0.018910` | `0.016919` | `0.015929` | **`6.21%`** |

**Diagnosis of the $16^3 \to 20^3 \to 24^3 \to 32^3$ non-monotonicity:** At fixed $N_x = 32$, Matsubara frequency convergence is smooth (`1.09%` for weak $\alpha=0.80$, `6.21%` for Hertz–Millis $\alpha=1.00$). By contrast, momentum-grid convergence is **non-monotonic** (`[0.01038, 0.03164]` at $M=256$ for weak $\alpha=0.80$, and `[0.01380, 0.02424]` for Hertz–Millis $\alpha=1.00$), which also explains the artificial `16^3` weak-coupling dip at $\alpha=0.80$ (`0.01031` at auto $M=232$, producing the spurious `19.11` secant; on `24^3` the weak curve decreases monotonically from `0.1756` at $\alpha=0$ through `0.0339` at $\alpha=0.80$ to `0.0245` at $\alpha=1.00$). Independent bare-dispersion checks confirm discrete 3D Fermi-surface shell aliasing: at $T=0.015t$ and $\alpha=1$, the static ratio $\lambda_d^*/\lambda_Z^*$ still bounces `0.210 (16^3) -> 0.327 (20^3) -> 0.509 (24^3) -> 0.336 (32^3) -> 0.401 (48^3) -> 0.329 (64^3)` because $\Delta\epsilon \sim |\nabla\epsilon|\Delta k \gg \pi T$. Thus, weak-coupling 3D points ($T_c/T_{\mathrm{sf}} \lesssim 0.04$) establish the **qualitative** enhancement trend (weak coupling boosts 2D/3D anisotropy well above strong coupling, and Hertz–Millis constant damping suppresses $T_c/T_{\mathrm{sf}}$ while raising 2D/3D ratio), **not** continuum-converged digits.

### 2.4 Electronic vs. Magnetic Anisotropy Partial-Derivative Crossover

Finite-difference derivatives ($h = 0.02$, $\kappa^2=0.25, g^2\chi_0/t=3.5$) confirm the crossover on both `16^3` and `24^3`:
- At $\alpha_0 = 0.15$: $\partial\ln T_c/\partial\alpha_m = -0.584$ (`-0.581` on `24^3`) vs. $\partial\ln T_c/\partial\alpha_t = -0.172$ (`-0.204` on `24^3`).
- At $\alpha_0 = 0.25$: $\partial\ln T_c/\partial\alpha_m = -0.624$ (`-0.644` on `24^3`) vs. $\partial\ln T_c/\partial\alpha_t = -0.390$ (`-0.435` on `24^3`).
- At $\alpha_0 = 0.35$: **crossover** — electronic hopping ($\partial\ln T_c/\partial\alpha_t = -0.850$, `-0.781` on `24^3`) overtakes magnetic anisotropy ($\partial\ln T_c/\partial\alpha_m = -0.733$, `-0.737` on `24^3`).

---

## 3. Theorem 2 — Conditional Inflection Window & Weak-Coupling Amplification

Consider the pairing-scale relation $T_c(\lambda) = T_{\mathrm{sf}} f(\lambda)$ with $f(\lambda) = \exp(-1/\lambda)$ ($\lambda > 0$). Exact differentiation yields:

$$f'(\lambda) = \frac{f(\lambda)}{\lambda^2}, \qquad f''(\lambda) = \frac{1 - 2\lambda}{\lambda^4} f(\lambda), \qquad f'''\!\left(\tfrac{1}{2}\right) = -32 e^{-2}.$$

Hence $f(\lambda)$ has a **unique inflection point** at $\lambda_* = 1/2$, where $T_c/T_{\mathrm{sf}} = e^{-2} \approx 0.135335$ and the slope attains its global maximum $4 e^{-2} T_{\mathrm{sf}} \approx 0.541341\,T_{\mathrm{sf}}$. Defining the tangent-line linear window by $|f(\lambda) - L(\lambda)| / f(1/2) \le \varepsilon$, certified 80-dps bisection gives:

| Tolerance $\varepsilon$ | $[\lambda_{\mathrm{lo}}, \lambda_{\mathrm{hi}}]$ | Window width $\Delta\lambda$ (cubic approx.) | $[T_c/T_{\mathrm{sf}}]_{\mathrm{lo, hi}}$ | $T_c$ dynamic range |
| --- | --- | --- | --- | --- |
| `1%` | `[0.3858, 0.6345]` | `0.2486` (`0.2466`) | `[0.0749, 0.2068]` | **`2.76×`** |
| `5%` | `[0.3138, 0.7457]` | `0.4319` (`0.4217`) | `[0.0413, 0.2616]` | **`6.33×`** |
| `10%` | `[0.2713, 0.8233]` | `0.5520` (`0.5313`) | `[0.0251, 0.2968]` | **`11.83×`** |

**Explicit conditionality in physical $c/a$-space (verified symbolically in `verify.py`):** Let $x = c/a$, $T_c(x) = T_{\mathrm{sf}}(x) e^{-1/\lambda(x)}$. By the chain rule,

$$\frac{d^2 T_c}{dx^2} = e^{-1/\lambda}\!\left[T_{\mathrm{sf}}'' + \frac{2 T_{\mathrm{sf}}' \lambda'}{\lambda^2} + T_{\mathrm{sf}}\!\left(\frac{\lambda''}{\lambda^2} + \frac{1-2\lambda}{\lambda^4}(\lambda')^2\right)\right].$$

Therefore, the $5\%$ tangent window in $\lambda$-space transfers directly to an approximately linear $T_c(c/a)$ window **only conditionally** on:
1. **$T_{\mathrm{sf}}(c/a)$ varying negligibly** across the alloy series ($T_{\mathrm{sf}}', T_{\mathrm{sf}}'' \approx 0$) and falling inside the admissible fixed-$T_{\mathrm{sf}}$ band placing both endpoints inside $[0.04131, 0.26159]$:
   - Ce-115 digitized `[0.391, 2.297] K` (`5.87×`): requires **$T_{\mathrm{sf}} \in [8.78, 9.46]\text{ K}$** (only a `7.8%` wide band; printed `[0.40, 2.30] K`, `5.75×`, gives `[8.79, 9.68] K`).
   - Pu-115 digitized `[8.588, 18.535] K` (`2.16×`): requires **$T_{\mathrm{sf}} \in [70.85, 207.88]\text{ K}$** (printed `[8.5, 18.5] K`, `2.18×`, gives `[70.72, 205.75] K`).
   Strong variation of $T_{\mathrm{sf}}$ with $c/a$ (e.g., via hybridization or Kondo-scale evolution) alters both the slope and curvature directly through the $T_{\mathrm{sf}}'$ and $T_{\mathrm{sf}}''$ terms.
2. **$\lambda(c/a)$ varying approximately linearly with $c/a$** ($\lambda'' \approx 0$). Nonlinear $\lambda(x)$ shifts the inflection point: for example, `SymPy` proves that a decreasing power law $\lambda(x) \propto x^{-\nu}$ shifts the inflection to $\lambda_*^{(\nu)} = \nu/(\nu-1) > 1$ ($T_c/T_{\mathrm{sf}} = e^{-(\nu-1)/\nu}$: `0.607` for $\nu=2$, `0.459` for $\nu=4.5$, `0.424` for $\nu=7$), whereas a concave increasing coupling ($\lambda'' < 0$, as in $\lambda_{\mathrm{eff}}(c/a) = \lambda_{2D} - k(a/c)^\nu$) makes $T_c''(\lambda=1/2) < 0$ strictly, moving the inflection to $\lambda_* < 1/2$.

At the same time, $f(\lambda)$ saturates exponentially toward a finite ceiling as $\alpha \to 0$, contradicting unbounded linear extrapolation (Pagliuso *et al.* `cond-mat/0107266v2`, p. 4; Ce-115 OLS predicts $327.6\text{ K}$ at $c/a=6$).

Moreover, the logarithmic slope satisfies:

$$\frac{d\ln T_c}{d(c/a)} = \frac{1}{\lambda^2}\frac{d\lambda}{d(c/a)} = \ln^2\!\left(\frac{T_{\mathrm{sf}}}{T_c}\right)\frac{d\lambda}{d(c/a)}.$$

At $T_c/T_{\mathrm{sf}} = 0.20, 0.10, 0.05, 0.02, 0.01$, the amplification factor $\ln^2(T_{\mathrm{sf}}/T_c)$ grows from **`2.59`** to **`5.30`**, **`8.97`**, **`15.30`**, and **`21.21`**, respectively.

---

## 4. Result 3 — Numerical Harrison Hopping-Anisotropy Deficit Estimate & Pu/Ce Slope Ratio

*Scope note (narrowed from "Theorem 3" in Rev-1):* Because the Eliashberg derivative $|d\ln T_c/d\alpha|$ is obtained numerically on finite $k$-meshes — and exhibits resolution sensitivity near $\alpha = 1$ (on `16^3, M=48`, the `[0.70, 0.75]` secant is `2.2138` at `ttol=1e-4`, exceeding the coarse `[0.70, 0.80]` secant `2.1204` reported previously!) — the deficit factors below are strictly **numerical estimates** along an assumed anisotropy path, **not** a rigorous theorem or certified continuum upper bound.

For the Harrison power law $\alpha(c/a) = (a/c)^\nu$, exact 80-dps `mpmath.iv` gives $\alpha(1.623)$ and $|d\alpha/d(c/a)| = \nu(a/c)^{\nu+1}$. We evaluate **two** paths at benchmark $\kappa^2=0.25, g^2\chi_0/t=5.0$:
1. **Assumed common path** $\alpha_t = \alpha_m = \alpha$ (checked across `16^3`, `20^3`, `24^3`, `32^3`):
   - Peak secants over $[0, 1]$: `2.2235` (`16^3`, `[0.95, 1.00]`), **`2.1441`** (`24^3, M=64`, `[0.775, 0.800]`), **`2.7114`** (`32^3, M=64`, `[0.95, 1.00]`), and **`3.2289`** (`20^3, M=128`, `[0.90, 0.95]`). Thus the multi-grid upper envelope is **`3.2289`**.
   - **Locally** near Ce-115's Harrison $\alpha$ values ($\le 0.38$, where `16^3` and `24^3` agree to $<3\%$), the `24^3` slope is much smaller: `1.1182` ($pp$, `[0.35, 0.40]`), `0.4629` ($fp$, `[0.10, 0.15]`), and `0.1643` ($ff$, `[0.00, 0.05]`).
2. **Alternative superexchange path** $\alpha_m = \alpha_t^2$ ($J_\perp \propto t_\perp^2/U$, `24^3`): strictly decreasing with $\alpha_t$, peak secant `2.6930` (benchmark `M=64`, `[0.80, 0.90]`) and `4.1455` (weak `g2=2.5, M=128`, `[0.70, 0.80]`).

| Orbital channel ($\nu$) | $\alpha(1.623)$ | $\|d\alpha/d(c/a)\|$ | Local `24^3` common deficit | Global `24^3` common deficit (`2.144`) | Grid-env common deficit (`3.229`) | Superexchange `24^3` global deficit (`2.693`) | Weak SE `24^3` global deficit (`4.146`) | Req. $2\beta a$ (env) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $pp$ ($\nu = 2$) | `0.3796` | `0.4678` | **`124.3×`** | `64.9×` | **`43.1×`** | `51.6×` | `33.5×` | `53.07` |
| $fp$ ($\nu = 4.5$) | `0.1131` | `0.3137` | **`448.0×`** | `96.7×` | **`64.2×`** | `77.0×` | `50.0×` | `178.08` |
| $ff$ ($\nu = 7$) | `0.0337` | `0.1454` | **`2723.0×`** | `208.7×` | **`138.6×`** | `166.1×` | `107.9×` | `597.60` |

(Local `24^3` superexchange deficits are `186.9×` ($pp$), `2074×` ($fp$), and `34,682×` ($ff$); weak superexchange local deficits are `81.7×` ($pp$), `628.0×` ($fp$), and `8058×` ($ff$).) Requiring $2\beta a \ge 53$ for exponential interlayer tunneling remains unphysically steep for single-band hopping anisotropy alone. Thus, within the Monthoux–Lonzarich single-band model, **pure geometric variation of $(\alpha_t, \alpha_m)$ via $c/a$ falls roughly one to three orders of magnitude short of Ce-115's observed `65.05` logarithmic slope** across both tested paths and all tested grids; weak-coupling amplification and/or co-variation of $T_{\mathrm{sf}}$, $\kappa^{-1}$, and $\lambda_{\mathrm{eff}}$ must contribute (consistent with $V_{pf}$ rising from $2.030$ to $2.066\text{ eV}$ across $\mathrm{CeRhIn}_5 \to \mathrm{CeCoIn}_5$ in Kumar *et al.* 2004 Table II and the $f$–$p$ orbital anisotropy shift in Willers *et al.* 2015).

**Ce-115 vs. Pu-115 slope-ratio decomposition:**
- Absolute slope ratio (OLS): $1021.10 / 74.54 = \mathbf{13.70\times}$ (York EIV: $1030.53 / 74.52 = \mathbf{13.83\times}$).
- Mean-$T_c$ ratio: $13.1525 / 1.0865 = \mathbf{12.11\times}$; end-member $T_c$ ratio ($\mathrm{PuCoGa}_5/\mathrm{CeCoIn}_5$): $18.5 / 2.3 = \mathbf{8.04\times}$.
- Logarithmic slope ratio: $78.42 / 65.05 = \mathbf{1.206\times}$ (midpoint relative slope ratio: $77.64 / 68.60 = \mathbf{1.132\times}$).
- Hybridization-scale proxy from Kumar *et al.* (2004) Table II (`cond-mat/0405043v1`, p. 10): $(V_{pf}^{\mathrm{PuCoGa}_5}/V_{pf}^{\mathrm{CeCoIn}_5})^2 = (5.229 / 2.066)^2 = \mathbf{6.406}$ (same order as the $8.04\times$ end-member $T_c$ ratio, while $V_{pf}(P_{\max})$ across $\mathrm{CeRhIn}_5, \mathrm{CeIrIn}_5, \mathrm{CeCoIn}_5$ agrees to **$0.28\%$**, $2.130$–$2.136\text{ eV}$).

---

## 5. Theorems 4 & 5 — Uniaxial Pressure Separation and CEF $\Gamma_7$ Non-Monotonicity

### 5.1 Theorem 4: Audit of Dix *et al.* (2009) (`arXiv:0908.4366v1`)

From $\mathrm{CeIrIn}_5$ uniaxial pressure slopes $\partial T_c/\partial p_a = +56\text{ mK/kbar}$ and $\partial T_c/\partial p_c = -66\text{ mK/kbar}$:
- Hydrostatic sum identity: $\partial T_c/\partial p_V = 2\partial T_c/\partial p_a + \partial T_c/\partial p_c = \mathbf{46.0\text{ mK/kbar}}$ — a factor of **$1.84\times$** above the direct hydrostatic measurement of $25.0\text{ mK/kbar}$.
- Rescaling all 6 Table I rows to $\Delta V_{pf} = 0.2\%$ reproduces every printed `Tc_scaled` and `ca_scaled` entry to $\le 0.0005\text{ K}$ and $\le 5\times 10^{-5}$ (note the printed $a$-axis row `0.5543 K` uses the rounded `dVpf=0.35%` rather than exact `0.3557%` which gives `0.5518 K`).
- OLS slope on the 6 rescaled points: **`43.565 K`** (omitting $c$-axis: **`44.185 K`**, matching the paper's printed `44 K`).

### 5.2 Theorem 5: Exact $\Gamma_7$ Quadrupole, Kramers Moments & Sign Reversal

For the tetragonal Ce$^{3+}$ ($J=5/2, g_J = 6/7$) ground-state doublet $|\Gamma_7^\pm\rangle = \alpha|\pm 5/2\rangle - \sqrt{1-\alpha^2}|\mp 3/2\rangle$, `SymPy` proves:

$$\langle 3J_z^2 - J(J+1) \rangle = 2(6\alpha^2 - 1), \qquad \mu_{\mathrm{eff}} = \sqrt{\mu_z^2 + 2\mu_\perp^2} = \frac{6}{7}\sqrt{\frac{1}{4}(8\alpha^2 - 3)^2 + 10\alpha^2(1 - \alpha^2)}.$$

The quadrupole moment vanishes identically at the cubic value $\alpha^2 = 1/6$ ($\mu_{\mathrm{eff}} = 5\sqrt{3}/7 \approx 1.2372\,\mu_B$). Against Willers *et al.* (2015) Table I (`arXiv:1309.3409v2`, p. 5):
- Exact Kramers $\mu_{\mathrm{eff}}$ runs `1.6%`–`3.9%` above printed $\mu_{\mathrm{CEF}}^{\mathrm{par}}$ (`1.336` vs. `1.31`, `1.247` vs. `1.20`, `1.241` vs. `1.20` $\mu_B$).
- The printed linear-midpoint claim $\alpha^2 = 0.321$ differs slightly from the arithmetic mean $0.5(0.407 + 0.242) = 0.3245$ (reflecting XAS linear-dichroism averaging).
- **Certified non-monotonicity (`mpmath.iv`, $\Delta\alpha^2 = \pm 0.005$):**
  - $\mathrm{CeRhIn}_5 \to \mathrm{CeIrIn}_5$: $\Delta\alpha^2/\Delta(c/a) \in [+14.09, +15.91]$ (strictly **positive**!).
  - $\mathrm{CeIrIn}_5 \to \mathrm{CeCoIn}_5$: $\Delta\alpha^2/\Delta(c/a) \in [-4.78, -4.04]$ (strictly **negative**!).

This proves $\alpha^2$ cannot be a monotonic function of $c/a$; CEF mixing distinguishes magnetic vs. superconducting ground states across $\mathrm{CeRh}_{1-x}\mathrm{Ir}_x\mathrm{In}_5$ rather than driving the unified linear $T_c(c/a)$ slope directly.

---

## 6. Statistical Reanalysis & Breakdown Regimes

### 6.1 Dataset A (Digitized Bauer *et al.* 2004 Fig. 13 via Stewart 2017 `arXiv:1705.05593v2`, p. 38)

Major-tick calibration residuals: Ce $c/a$ $3.03\times 10^{-5}$, Ce $T_c$ $0.0012\text{ K}$; Pu $c/a$ $1.49\times 10^{-5}$, Pu $T_c$ $0.020\text{ K}$ (tagged `digitized_from_figure` in `data/experimental_datasets.json`). Assigned digitization errors: $\sigma_{c/a} = 0.0005$, $\sigma_{T_c}^{\mathrm{Ce}} = 0.03\text{ K}$ (`0.04 K` for two-transition $\mathrm{CeCo}_{0.5}\mathrm{Ir}_{0.5}\mathrm{In}_5$), $\sigma_{T_c}^{\mathrm{Pu}} = 0.15\text{ K}$.

| Family | $n$ | OLS Slope (K) | York EIV Slope (K) | $R^2$ | $d\ln T_c/d(c/a)$ [95% MC CI] | OLS Quad $c_2$ ($p$) | EIV $\chi^2_{\mathrm{lin}} \to \chi^2_{\mathrm{quad}}$ ($\Delta\chi^2$, $p_{\mathrm{LRT}}$) | EIV $c_2$ (K) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ce-115 (all) | `6` | `74.54` | `74.52 ± 2.22` | `0.9933` | `65.05` `[60.35, 70.01]` | `-361` (`0.493`) | `6.646 -> 4.712` (`1.934`, `0.164`) | `-466 ± 328` ($z=-1.42$) |
| Ce-115 (excl. $\mathrm{CeCo}_{0.5}\mathrm{Ir}_{0.5}\mathrm{In}_5$) | `5` | `73.24` | `73.33 ± 2.25` | `0.9979` | `64.35` `[59.46, 69.78]` | `-471` (`0.00146`\*) | `2.211 -> 0.006` (**`2.205`**, **`0.138`**) | `-470 ± 318` ($z=-1.48$) |
| Pu-115 | `4` | `1021.10` | `1030.53 ± 68.43` | `0.9901` | `78.42` `[68.56, 89.56]` | `-35898` (`0.306`) | `2.270 -> 0.316` (`1.955`, `0.162`) | `-41286 ± 26075` ($z=-1.58$) |

- **Model selection (all 6 Ce-115):** OLS linear ($\mathrm{AICc} = -16.98$, $\mathrm{BIC} = -29.60$) strongly beats exponential ($\mathrm{AICc} = -4.67$, $\mathrm{BIC} = -17.29$) and quadratic ($\mathrm{AICc} = +11.92$, $\mathrm{BIC} = -28.91$). Fixed-noise bivariate EIV AICc also prefers linear over quadratic on **both** `n = 6` (`14.65` vs. `22.71`) and `n = 5` (`12.21` vs. `30.01`).
- **Qualified saturation inference (Rev-1):** \*The tiny OLS $p = 0.00146$ ($F = 681.5$) after excluding two-transition $\mathrm{CeCo}_{0.5}\mathrm{Ir}_{0.5}\mathrm{In}_5$ (`resid = -0.100 K`, Cook's $D = 0.395$) reflects post-selection on `n = 5` (`dof = 2`, `RSS_quad = 1.45e-5 K^2`, far below digitization variance $\sigma_{T_c}^2 = 9\times 10^{-4}\text{ K}^2$) **and** omission of coordinate errors ($\sigma_{c/a} \cdot b \approx 0.037\text{ K} > \sigma_{T_c}$ for Ce-115, and $0.515\text{ K} \gg 0.15\text{ K}$ for Pu-115). With $y$-errors alone, $\Delta\chi^2 = 5.49$ ($p = 0.019$); with exact bivariate errors in **both** coordinates, the linear fit already gives $\chi^2/\mathrm{dof} = 2.211/3 = 0.74$ ($p = 0.530$), and adding a quadratic term reduces $\chi^2$ by only **`2.205` ($\approx 2.21$, LRT $p = 0.138$)**. Across **all 6 leave-one-out `n = 5` subsets** of Ce-115: dropping `CeIrIn5` gives an even larger EIV $\Delta\chi^2 = 2.804$ ($p = 0.094$), while dropping `CeCoIn5` flips the curvature **convex** ($c_2 = +385.8\text{ K}$ OLS, $+66.4\text{ K}$ EIV, $\Delta\chi^2 = 0.004$). Hence, the digitized Ce-115 and Pu-115 data alone provide **no statistically significant detection of concave saturation**; concavity is at most a weak, selection-sensitive hint, and the substantive refutation of unbounded linear growth rests on the high-$c/a$ breakdown compounds below and the finite 2D Eliashberg ceiling.

### 6.2 Dataset B — Breakdown Regimes (Printed Primary Data)

1. **$\mathrm{CeRhIn}_5$ under hydrostatic pressure (`cond-mat/0209005v4`, Table I):** $c/a$ is non-monotonic — dropping by $-0.00263$ ($7.75\sigma$) from $3.97$ to $5.18\text{ GPa}$, then rising by $+0.00176$ ($5.08\sigma$) from $5.18$ to $7.54\text{ GPa}$ — breaking simple ambient-doping $T_c$–$c/a$ linearity.
2. **$\mathrm{PuCoIn}_5$ volume expansion (`arXiv:1106.4314v1` & Bauer 2012 metadata):** Lattice constants $a = 4.574\text{ \AA}, c = 7.439\text{ \AA}$ give $V = 1050.28\text{ a.u.}^3$ (matching Zhu 2011 printed $1050.5\text{ a.u.}^3$ to $0.02\%$; exact expansion over $\mathrm{PuCoGa}_5$ $820.2\text{ a.u.}^3$ is **$28.08\%$**). At $c/a = 1.62637$, the $\mathrm{PuCo}_{1-x}\mathrm{Rh}_x\mathrm{Ga}_5$ line predicts **`41.72 K`**, versus actual $T_c = 2.5\text{ K}$ — a **`39.22 K` deficit** driven by bandwidth narrowing and suppressed $T_{\mathrm{sf}}$.
3. **High-$c/a$ layered compounds (`arXiv:2108.09090v1` Table I & Aoki 2007):** All 7 rows of Song (2021) Table I recompute $c/a$ within `0.00038` of printed values. $\mathrm{CePt}_2\mathrm{In}_7$ ($c/a = 4.692, T_c = 2.1\text{ K}$ at $3.5\text{ GPa}$) and $\mathrm{NpPd}_5\mathrm{Al}_2$ ($I4/mmm$ doubled cell, $c/a = 3.5463, T_c = 4.9\text{ K}$ vs. Ce-line prediction `144.71 K`) refute unbounded linear extrapolation.

---

## 7. Primary-Source Audit & Verified Catches

Full audit is stored in [`data/primary_sources_audit.json`](data/primary_sources_audit.json), strictly partitioned into **`checked_by_calculation` (8 entries, `CALC-01`–`CALC-08`)** and **`manual_reading_only` (12 entries, `MAN-01`–`MAN-12`)**, with **zero hardcoded `verified`/`confirmed` booleans**.

Key verified catches:
- **`CALC-01` (Stewart 2017, `arXiv:1705.05593v2`, Sec. 4.3.1, Fig. 13 caption, PDF p. 38):** States Ce-115 and Pu-115 share *"the same linear behavior ... along with the same slope"*, omitting *"relative"* (compare Dix *et al.* `arXiv:0908.4366v1`). Actual dual axes differ by $13.70\times$ in absolute slope ($1021.10\text{ K}$ vs. $74.54\text{ K}$); only the logarithmic slope agrees within $1.21\times$ ($78.42$ vs. $65.05$).
- **`CALC-02` (Pagliuso *et al.* `cond-mat/0107266v2`, p. 4):** Linear room-temperature extrapolation at $c/a = 6$ ($327.6\text{ K}$) is falsified by $\mathrm{NpPd}_5\mathrm{Al}_2$, $\mathrm{CePt}_2\mathrm{In}_7$, and the finite 2D Eliashberg saturation ceiling.
- **`CALC-04` (Dix *et al.* `arXiv:0908.4366v1`, Table I):** Uniaxial sum $2(56) - 66 = 46.0\text{ mK/kbar}$ exceeds direct hydrostatic `25.0 mK/kbar` by `1.84×`; `CeIrIn5 (5.17 kbar, a-axis)` printed `0.5543 K` uses rounded `0.35%` rather than exact `0.3557%` (`0.5518 K`).
- **`CALC-05` (Willers *et al.* `arXiv:1309.3409v2`, Table I vs. `arXiv:1003.0300v1`):** Updated $\alpha^2$ (`CeRhIn5`: `0.384 -> 0.407`, `CeIrIn5`: `0.250 -> 0.242`, `CeCoIn5`: `0.130 -> 0.123`); exact Kramers moment runs $1.6$–$3.9\%$ above printed $\mu_{\mathrm{CEF}}^{\mathrm{par}}$; printed midpoint `0.321` vs. linear average `0.3245`; certified sign flip of $\Delta\alpha^2/\Delta(c/a)$.
- **`CALC-07` (Zhu *et al.* `arXiv:1106.4314v1` vs. Koutroulakis *et al.* `arXiv:1312.5404v2`):** Exact $\mathrm{PuCoIn}_5$ volume expansion is `28.08%` (printed `28%` in Zhu, rounded to *"about 30%"* in Koutroulakis); $T_c = 2.5\text{ K}$ (Zhu) vs. $\simeq 2.3\text{ K}$ (Koutroulakis); $\mathrm{PuRhGa}_5$ $T_c = 8.7\text{ K}$ (Zhu) vs. `8.5 K` (Stewart 2017).

---

## 8. Open Questions Left Unresolved

1. Full multi-band, frequency- and momentum-dependent vertex-corrected DFT+DMFT Eliashberg calculations simultaneously varying $V_{pf}$, $\kappa$, $T_{\mathrm{sf}}$, and $\alpha_t, \alpha_m$ across $\mathrm{Ce(Rh,Ir,Co)In}_5$ and $\mathrm{Pu(Co,Rh)Ga}_5$.
2. Continuum-limit ($N_x \ge 64$ with tetrahedron/Fermi-surface-adapted integration) 3D Eliashberg evaluation at weak coupling ($T_c/T_{\mathrm{sf}} \lesssim 0.04$) to remove discrete $k$-mesh shell aliasing, plus a rigorous analytical bound on $|d\ln T_c/d\alpha|$.
3. Direct experimental separation of antiferromagnetic spin fluctuations vs. valence fluctuations / composite pairing in $\mathrm{PuCoGa}_5$ and $\mathrm{PuRhGa}_5$, plus high-pressure $c/a(P)$ XRD on $\mathrm{PuCo}_{1-x}\mathrm{Rh}_x\mathrm{Ga}_5$.
4. First-principles derivation of the empirical $13.7\times$ absolute / $1.21\times$ relative Pu-to-Ce slope ratio beyond the $V_{pf}^2$ scaling proxy.
