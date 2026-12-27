# Origin of the Approximate Linear $T_c$–$c/a$ Trends in Ce-115 and Pu-115 Superconducting Alloys (Partial Result)

**Problem:** Physics Commons **PC-2044** (`PC-002044`, open, `has_checker: false`)  
**Claim status:** **Partial result**  
**Primary card sources:** G. R. Stewart, *Adv. Phys.* **66**, 75–196 (2017), DOI `10.1080/00018732.2017.1331615` (`arXiv:1705.05593v2`); J.-J. Song *et al.*, *Chin. Phys. Lett.* **38**, 107402 (2021), DOI `10.1088/0256-307X/38/10/107402` (`arXiv:2108.09090v1`).

---

## 0. Scope and Executive Summary

This work does **not** solve the full multi-band, dynamical-vertex, DFT+DMFT problem for Ce $4f$ and Pu $5f$ pairing (nor resolve whether valence fluctuations or composite pairing supersede spin fluctuations in $\mathrm{PuCoGa}_5$). Those questions remain explicitly open in the literature (e.g., Stewart 2017, Sec. 4.3.1, citing Sarrao & Thompson 2007).

Instead, this partial result resolves the quantitative structure and physical limits of the empirical linear $T_c$–$c/a$ correlations across five machine-verified pillars:

1. **Exact spectral-integral theorem (Theorem 1):** Closed-form evaluation, removable-singularity limit, positivity/monotonicity, $1/\nu^2$ tail coefficient, and Kramers–Kronig limit for Monthoux & Lonzarich (*Phys. Rev. B* **66**, 224504 (2002), `cond-mat/0207556v1`) Eq. (7.3), certified via `SymPy 1.14.0` and 80-dps `mpmath.iv` (max quadrature error $1.91 \times 10^{-75}$).
2. **Zero-dependency C++17 3D anisotropic spin-fluctuation Eliashberg solver (`eliashberg_115.cpp`):** Exact mixed-radix 3D FFT + zero-padded Matsubara frequency FFT convolution (direct $O(M^2)$ error $1.91 \times 10^{-15}$; independent Python/`numpy` $8^3, M=16$ cross-check to $4.31 \times 10^{-12}$ on $\lambda_d$, $4.64 \times 10^{-11}$ on $\mu$, and $4.23 \times 10^{-16}$ on static $\lambda_d^*$). Reproduces all four corners of Monthoux & Lonzarich Fig. 1a (`2D`: $0.2447$ vs. $\sim 0.25$; `3D`: $0.0678$ vs. $\sim 0.07$; enhancement $3.607\times$), reaches $0.02\%$ Matsubara and $0.21\%$ grid convergence in 2D, quantifies weak-coupling enhancement up to $8.42\times$ ($g^2\chi_0/t = 2.5$), decomposes electronic vs. magnetic anisotropy derivatives, and confirms robustness under Hertz–Millis constant AFM damping ($\eta = T_{\mathrm{sf}}$).
3. **Exact linear-window, curvature, and weak-coupling amplification theorem (Theorem 2):** For $T_c(\lambda) = T_{\mathrm{sf}} e^{-1/\lambda}$, the unique inflection point lies at $\lambda_* = 1/2$ ($T_c/T_{\mathrm{sf}} = e^{-2} \approx 0.135335$), surrounded by a $5\%$-linearity window spanning a **$6.332\times$ dynamic range in $T_c$** ($T_c/T_{\mathrm{sf}} \in [0.0413, 0.2616]$) — broad enough to make both $\mathrm{CeIrIn}_5 \to \mathrm{CeCoIn}_5$ ($5.75\times$) and $\mathrm{PuRhGa}_5 \to \mathrm{PuCoGa}_5$ ($2.16\times$) appear nearly linear. Weak coupling amplifies the logarithmic slope as $d\ln T_c / d\lambda = \ln^2(T_{\mathrm{sf}}/T_c)$ ($8.97$–$21.21$ at $T_c/T_{\mathrm{sf}} = 0.05$–$0.01$).
4. **Quantitative no-go / deficit factor for pure hopping anisotropy & Ce/Pu slope ratio (Theorem 3):** Combining our C++17 Eliashberg $\left|\partial\ln T_c/\partial\alpha\right|$ with Harrison power-law scaling $\alpha(c/a) = (a/c)^\nu$ ($\nu \in \{2, 9/2, 7\}$) yields pure geometric slopes $0.992$ ($pp$), $0.665$ ($fp$), and $0.308$ ($ff$) at $c/a = 1.623$ — **falling short of the experimental Ce-115 logarithmic slope $65.05$ by factors of $65.6\times$, $97.8\times$, and $211.0\times$** (and still $86.8\times$ short for $ff$ at the weakest-coupling sweep $g^2\chi_0/t=2.5$). Thus pure single-band geometric anisotropy in $\alpha_t, \alpha_m$ alone cannot explain the steepness of $T_c(c/a)$; weak-coupling amplification and co-variation of $T_{\mathrm{sf}}$, $\kappa^{-1}$, and $\lambda_{\mathrm{eff}}$ must contribute.
5. **Statistical reanalysis, CEF non-monotonicity, and primary-source catches (Theorems 4–5):** Sub-pixel calibration of Bauer *et al.* (*PRL* **93**, 147005 (2004)) Fig. 13 (reprinted in Stewart 2017, PDF p. 38) proves the caption's claim *"along with the same slope"* omits *"relative"*: the absolute slope $dT_c/d(c/a)$ is **$13.70\times$ steeper** in Pu-115 ($1021.10\text{ K}$ vs. $74.54\text{ K}$ OLS; $13.83\times$ by York EIV), whereas the logarithmic slope matches within **$1.21\times$** ($78.42$ vs. $65.05$). Certified interval bounds also establish the sign reversal of $\Delta\alpha^2/\Delta(c/a)$ in the CEF $\Gamma_7$ ground state across $\mathrm{CeRh}_{1-x}\mathrm{Ir}_x\mathrm{In}_5$ and $\mathrm{CeCoIn}_5$, reproduce Dix *et al.* (2009) Table I ($46$ vs. $25\text{ mK/kbar}$ hydrostatic sum, $43.56\text{ K}$ rescaled slope), and quantify breakdown regimes ($\mathrm{CeRhIn}_5$ under pressure, $\mathrm{PuCoIn}_5$ volume expansion, $\mathrm{CePt}_2\mathrm{In}_7$, $\mathrm{NpPd}_5\mathrm{Al}_2$).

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

`eliashberg_115.cpp` solves M&L Eqs. (7.4)–(7.6) directly on the Matsubara axis without Pao–Bickers frequency coarse-graining, using a self-contained mixed-radix (2/3/5) 3D FFT, exact zero-padded 1D Matsubara frequency FFT convolution, normal-state chemical potential bisection maintaining $n = 1.1$ identically, and power iteration for the leading $d_{x^2-y^2}$ singlet gap eigenvalue $\Lambda(T) = 1 \implies T = T_c$, alongside high-resolution $48^3$ static $\lambda_Z^*, \lambda_d^*$ (Eqs. 3.1–3.12).

### 2.1 Verification & Convergence

- **Frequency-FFT vs. direct $O(M^2)$ sum:** max relative error `1.90964e-15` (and `1.14403e-14` in the initial `bench` job `64032322`).
- **Independent Python/`numpy` cross-check (`8×8×8, M=16, α_t=α_m=0.25, T=0.15t`):**
  - $|\Delta\mu| = 4.644 \times 10^{-11}$
  - $|\Delta Z_{\mathrm{node}}| = 1.515 \times 10^{-11}$, $|\Delta Z_{\mathrm{anti}}| = 2.341 \times 10^{-12}$
  - $|\Delta \lambda_d| = 4.308 \times 10^{-12}$
  - $|\Delta \lambda_Z^*| = 1.943 \times 10^{-16}$, $|\Delta \lambda_d^*| = 4.233 \times 10^{-16}$
- **Grid & Matsubara convergence ($\kappa^2 = 0.25, g^2\chi_0/t = 5.0$):**
  - **2D (`0, 0`):** `12^3, M=32`: $0.24535$; `16^3, M=32`: $0.24499$; `16^3, M=64`: $0.24466$; `16^3, M=128`: $0.24461$; `24^3, M=32`: $0.24517$ (Matsubara diff `0.02%`, grid diff `0.21%`).
  - **Intermediate (`0.2, 0.2`):** `16^3, M=32`: $0.22713$; `16^3, M=64`: $0.22666$; `24^3, M=32`: $0.22714$.
  - **3D (`1, 1`):** `16^3, M=32`: $0.06938$; `16^3, M=64`: $0.06738$; `16^3, M=128`: $0.06705$; `24^3, M=32`: $0.06865$.

### 2.2 Benchmark Against Monthoux & Lonzarich Fig. 1a & Fig. 3

| $(\alpha_t, \alpha_m)$ | $T_c/T_{\mathrm{sf}}$ (C++17, `16^3`) | $\lambda_d^*/\lambda_Z^*$ (`48^3`) | M&L Fig. 1a (`cond-mat/0207556v1`, p. 19) |
| --- | --- | --- | --- |
| `(0, 0)` (quasi-2D) | `0.2447` | `0.7091` (at $M=48$ static `0.6077` in `bench` `16^3`) | $\sim 0.25$ |
| `(1, 0)` (3D e⁻, 2D spin) | `0.1894` | `0.3472` (`16^3`) | $\sim 0.18$ |
| `(0, 1)` (2D e⁻, 3D spin) | `0.1789` | `0.4176` (`16^3`) | $\sim 0.17$ |
| `(1, 1)` (isotropic 3D) | `0.0678` | `0.3697` (`48^3`) | $\sim 0.07$ |

The 2D-to-3D ratio is **$3.607\times$** at benchmark coupling ($\kappa^2=0.25, g^2\chi_0/t=5.0$).

### 2.3 Coupling, Correlation-Length, and Hertz–Millis Sweeps

| $\kappa^2$ | $g^2\chi_0/t$ | Damping | $T_c(\alpha=0)/T_{\mathrm{sf}}$ | $T_c(\alpha_{\max})/T_{\mathrm{sf}}$ | 2D/3D Ratio | $\max |d\ln(T_c/T_{\mathrm{sf}})/d\alpha|$ |
| --- | --- | --- | --- | --- | --- | --- |
| `0.25` | `2.5` | M&L Eq. (2.7) | `0.1749` | `0.0208` ($\alpha=1.0$) | `8.42×` | `5.1523` |
| `0.25` | `3.5` | M&L Eq. (2.7) | `0.2097` | `0.0388` ($\alpha=1.0$) | `5.41×` | `3.0514` |
| `0.25` | `5.0` | M&L Eq. (2.7) | `0.2447` | `0.0678` ($\alpha=1.0$) | `3.61×` | `2.1204` |
| `0.50` | `5.0` | M&L Eq. (2.7) | `0.2356` | `0.0513` ($\alpha=1.0$) | `4.59×` | `2.6630` |
| `0.50` | `10.0` | M&L Eq. (2.7) | `0.3043` | `0.1227` ($\alpha=1.0$) | `2.48×` | `1.5813` |
| `1.00` | `10.0` | M&L Eq. (2.7) | `0.2828` | `0.0900` ($\alpha=1.0$) | `3.14×` | `1.9060` |
| `0.25` | `5.0` | Hertz–Millis ($\eta = T_{\mathrm{sf}}$) | `0.1140` | `0.0270` ($\alpha=0.9$) | `4.22×` | `3.8356` |
| `0.50` | `10.0` | Hertz–Millis ($\eta = T_{\mathrm{sf}}$) | `0.1389` | `0.0400` ($\alpha=1.0$) | `3.47×` | `2.1475` |

Two crucial physical results follow: (i) moving toward weak coupling (`g=10 -> 2.5`) magnifies the anisotropy ratio from $2.48\times$ to $8.42\times$ and steepens $\max|d\ln T_c/d\alpha|$ from $1.58$ to $5.15$; (ii) replacing M&L's $\hat{q}_-$ damping by constant Hertz–Millis damping cuts $T_c/T_{\mathrm{sf}}$ roughly in half while **increasing** anisotropy sensitivity ($2.12 \to 3.84$).

### 2.4 Electronic vs. Magnetic Anisotropy Partial-Derivative Crossover

Finite-difference derivatives ($h = 0.02$) reveal a crossover between magnetic and electronic dimensionality control:
- At $\alpha_0 = 0.15$ ($\kappa^2=0.25, g=3.5$): $\partial\ln T_c/\partial\alpha_m = -0.584$ dominates $3.4\times$ over $\partial\ln T_c/\partial\alpha_t = -0.172$.
- At $\alpha_0 = 0.25$: $\partial\ln T_c/\partial\alpha_m = -0.624$ vs. $\partial\ln T_c/\partial\alpha_t = -0.390$.
- At $\alpha_0 = 0.35$: **crossover** — electronic hopping anisotropy ($\partial\ln T_c/\partial\alpha_t = -0.849$) overtakes magnetic anisotropy ($\partial\ln T_c/\partial\alpha_m = -0.733$).

---

## 3. Theorem 2 — Why $T_c(c/a)$ Looks Nearly Linear (Inflection Window & Amplification)

Consider the universal pairing-scale relation $T_c(\lambda) = T_{\mathrm{sf}} f(\lambda)$ with $f(\lambda) = \exp(-1/\lambda)$ ($\lambda > 0$). Exact differentiation yields:

$$f'(\lambda) = \frac{f(\lambda)}{\lambda^2}, \qquad f''(\lambda) = \frac{1 - 2\lambda}{\lambda^4} f(\lambda), \qquad f'''\!\left(\tfrac{1}{2}\right) = -32 e^{-2}.$$

Hence $f(\lambda)$ has a **unique inflection point** at $\lambda_* = 1/2$, where $T_c/T_{\mathrm{sf}} = e^{-2} \approx 0.135335$ and the slope attains its global maximum $4 e^{-2} T_{\mathrm{sf}} \approx 0.541341\,T_{\mathrm{sf}}$. Defining the tangent-line linear window by $|f(\lambda) - L(\lambda)| / f(1/2) \le \varepsilon$, certified 80-dps bisection gives:

| Tolerance $\varepsilon$ | $[\lambda_{\mathrm{lo}}, \lambda_{\mathrm{hi}}]$ | Window width $\Delta\lambda$ (cubic approx.) | $[T_c/T_{\mathrm{sf}}]_{\mathrm{lo, hi}}$ | $T_c$ dynamic range |
| --- | --- | --- | --- | --- |
| `1%` | `[0.3858, 0.6345]` | `0.2486` (`0.2466`) | `[0.0749, 0.2068]` | **`2.76×`** |
| `5%` | `[0.3138, 0.7457]` | `0.4319` (`0.4217`) | `[0.0413, 0.2616]` | **`6.33×`** |
| `10%` | `[0.2713, 0.8233]` | `0.5520` (`0.5313`) | `[0.0251, 0.2968]` | **`11.83×`** |

This explains the apparent linearity qualitatively: $\mathrm{CeIrIn}_5 \to \mathrm{CeCoIn}_5$ spans $5.75\times$ in $T_c$ and $\mathrm{PuRhGa}_5 \to \mathrm{PuCoGa}_5$ spans $2.16\times$ — **both fit inside the $5\%$-error tangent window of a single sigmoidal pairing curve**, without requiring an underlying strictly linear law. At the same time, $f(\lambda)$ saturates exponentially toward a finite ceiling as $\alpha \to 0$, refuting Pagliuso *et al.*'s linear extrapolation *"c/a ≈ 6 would be a room temperature superconductor"* (`cond-mat/0107266v2`, p. 4; our Ce-115 OLS predicts $327.6\text{ K}$ at $c/a=6$).

Moreover, the logarithmic slope satisfies:

$$\frac{d\ln T_c}{d(c/a)} = \frac{1}{\lambda^2}\frac{d\lambda}{d(c/a)} = \ln^2\!\left(\frac{T_{\mathrm{sf}}}{T_c}\right)\frac{d\lambda}{d(c/a)}.$$

At $T_c/T_{\mathrm{sf}} = 0.20, 0.10, 0.05, 0.02, 0.01$, the amplification factor $\ln^2(T_{\mathrm{sf}}/T_c)$ grows from **`2.59`** to **`5.30`**, **`8.97`**, **`15.30`**, and **`21.21`**, respectively.

---

## 4. Theorem 3 — Harrison Hopping-Anisotropy Deficit Factor & Pu/Ce Slope Ratio

Under Harrison power-law scaling $\alpha(c/a) = (a/c)^\nu$, $\left|d\alpha/d(c/a)\right| = \nu(a/c)^{\nu+1}$. Combining certified 80-dps intervals at the Ce-115 midpoint $c/a = 1.623$ with our benchmark C++17 Eliashberg peak slope $\max|d\ln T_c/d\alpha| = 2.1204$ ($\kappa^2=0.25, g^2\chi_0/t=5.0$):

| Orbital channel ($\nu$) | $\alpha(1.623)$ | $|d\alpha/d(c/a)|$ | Pure M&L $|d\ln T_c/d(c/a)|$ | Deficit vs. Ce exp (`65.05`) | Required $2\beta a$ if $\alpha = e^{-2\beta c}$ |
| --- | --- | --- | --- | --- | --- |
| $pp$ ($\nu = 2$) | `0.3796` | `0.4678` | `0.9920` | **`65.6×`** | `80.8` |
| $fp$ ($\nu = 4.5$) | `0.1131` | `0.3137` | `0.6651` | **`97.8×`** | `271.2` |
| $ff$ ($\nu = 7$) | `0.0337` | `0.1454` | `0.3083` | **`211.0×`** | `910.0` |

Even at our weakest-coupling Eliashberg sweep ($\kappa^2=0.25, g^2\chi_0/t=2.5$, max slope `5.1523`), $ff$ ($\nu=7$) gives only `0.749` (**still $86.8\times$ short of Ce-115's `65.05`**). Requiring $2\beta a \ge 81$ for exponential interlayer tunneling is unphysically steep for a single-band hopping ratio alone. Therefore, within the Monthoux–Lonzarich single-band framework, **pure geometric variation of $\alpha_t, \alpha_m$ via $c/a$ cannot quantitatively account for the observed $\sim 65$–$78$ logarithmic slopes**: the experimental $T_c(c/a)$ slope must be amplified by weak-coupling proximity ($T_c \ll T_{\mathrm{sf}}$) and/or co-variation of $T_{\mathrm{sf}}$, magnetic correlation length $\kappa^{-1}$, and effective pairing coupling with chemical substitution (as directly evidenced by $V_{pf}$ rising from $2.030$ to $2.066\text{ eV}$ across $\mathrm{CeRhIn}_5 \to \mathrm{CeCoIn}_5$ in Kumar *et al.* 2004 Table II, and by the Ce-115 $f$–$p$ orbital anisotropy shift in Willers *et al.* 2015).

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

| Family | $n$ | OLS Slope (K) | York EIV Slope (K) | $\chi^2/\mathrm{dof}$ ($p$) | $R^2$ | $d\ln T_c/d(c/a)$ [95% MC CI] | Quad $c_2$ ($p$) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ce-115 (all) | `6` | `74.54` | `74.52 ± 2.22` | `1.66` (`0.156`) | `0.9933` | `65.05` `[60.35, 70.01]` | `-361` (`0.493`) |
| Ce-115 (excl. $\mathrm{CeCo}_{0.5}\mathrm{Ir}_{0.5}\mathrm{In}_5$) | `5` | `73.24` | `73.33 ± 2.25` | `0.74` (`0.530`) | `0.9979` | `64.35` `[59.46, 69.78]` | `-471` (**`0.00146`**) |
| Pu-115 | `4` | `1021.10` | `1030.53 ± 68.43` | `1.14` (`0.321`) | `0.9901` | `78.42` `[68.56, 89.56]` | `-35898` (`0.306`) |

- **Model selection (all 6 Ce-115):** Linear ($\mathrm{AICc} = -16.98$, $\mathrm{BIC} = -29.60$) strongly beats exponential ($\mathrm{AICc} = -4.67$, $\mathrm{BIC} = -17.29$) and quadratic ($\mathrm{AICc} = +11.92$, $\mathrm{BIC} = -28.91$).
- **Concave curvature signal:** Removing the two-transition outlier $\mathrm{CeCo}_{0.5}\mathrm{Ir}_{0.5}\mathrm{In}_5$ (`resid = -0.100 K`, Cook's $D = 0.395$) raises $R^2$ to `0.9979` and reveals a **statistically significant concave quadratic term** ($c_2 = -471\text{ K}, F = 681.5, p = 0.00146$), qualitatively consistent with Theorem 2's saturation toward the 2D ceiling. Pu-115 also shows a negative (concave) $c_2 = -35{,}898\text{ K}$ (underpowered at $n=4$).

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
2. Direct experimental separation of antiferromagnetic spin fluctuations vs. valence fluctuations / composite pairing in $\mathrm{PuCoGa}_5$ and $\mathrm{PuRhGa}_5$, plus high-pressure $c/a(P)$ XRD on $\mathrm{PuCo}_{1-x}\mathrm{Rh}_x\mathrm{Ga}_5$.
3. First-principles derivation of the empirical $13.7\times$ absolute / $1.21\times$ relative Pu-to-Ce slope ratio beyond the $V_{pf}^2$ scaling proxy.
