# PC-015584: Exact Point-Coulomb Dirac 2s Baseline and One-Loop Uehling Virial Audit for Heavy Lithiumlike Ions

> **Scope and Honesty Notice:** Physics Commons problem **`PC-015584`** asks for the complete *one-electron two-loop* QED correction ($\mathcal{O}(\alpha^2)$, all orders in $Z\alpha$) to the valence $2s$ $g$-factor of lithiumlike $^{208}\mathrm{Pb}^{79+}$ ($Z=82$) and $^{238}\mathrm{U}^{89+}$ ($Z=92$). The audited computation (`solve.py`, `results_0.json`–`results_5.json`) evaluates **only** the exact point-Coulomb Dirac $2s_{1/2}$ eigenstate, its Breit $g$-factor, the one-loop Uehling electric-potential energy shift $\Delta E_{\mathrm{Ueh}}(2s)$, and the one-loop Uehling virial $g$-factor functional $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}(2s) = \frac{4}{3}\langle -r V_{\mathrm{Ueh}}'(r)\rangle_{2s}$. It contains **no two-loop QED diagrams**, no one-loop self-energy, no Wichmann–Kroll higher-order vacuum polarization, and no finite-nuclear-size corrections. This submission is therefore an explicitly scoped, machine-verified **one-loop baseline audit**, not a solution to `PC-015584`.

---

## 1. Exact Point-Coulomb Dirac $2s_{1/2}$ Eigenstate and Breit $g$-Factor

Work in natural units $\hbar = c = m_e = 1$ with binding parameter $z = Z_{\mathrm{eff}}\alpha$ and fine-structure constant $\alpha^{-1} = 137.035999$ (as fixed in `solve.py`). For the $2s_{1/2}$ state ($n = 2$, $\kappa = -1$, radial quantum number $n_r = n - |\kappa| = 1$):

$$\gamma = \sqrt{\kappa^2 - z^2} = \sqrt{1 - z^2}.$$

The exact Dirac energy eigenvalue is:

$$E_{2s}(z) = \left[1 + \frac{z^2}{(1 + \gamma)^2}\right]^{-1/2} = \sqrt{\frac{1 + \gamma}{2}},$$

since $1 + \frac{1 - \gamma^2}{(1 + \gamma)^2} = 1 + \frac{1 - \gamma}{1 + \gamma} = \frac{2}{1 + \gamma}$. The exponential decay parameter is:

$$\lambda = \sqrt{1 - E_{2s}^2} = \sqrt{\frac{1 - \gamma}{2}} = \frac{z E_{2s}}{1 + \gamma}.$$

The exact Breit (1928) Dirac $g$-factor for an $ns_{1/2}$ state is:

$$g_{\mathrm{D}}(2s; z) = \frac{2}{3}\left(1 + 2 E_{2s}(z)\right) = \frac{2}{3}\left(1 + \sqrt{2\left(1 + \sqrt{1 - z^2}\right)}\right).$$

Expanding in powers of $z^2$ yields the exact rational series:

$$E_{2s}(z) = 1 - \frac{z^2}{8} - \frac{5 z^4}{128} - \frac{21 z^6}{1024} - \frac{429 z^8}{32768} - \cdots,$$

$$g_{\mathrm{D}}(2s; z) = 2 - \frac{z^2}{6} - \frac{5 z^4}{96} - \frac{7 z^6}{256} - \frac{143 z^8}{8192} - \cdots.$$

(In `verify.py`, every coefficient through $z^8$ is checked exactly in `fractions.Fraction`.)

### Radial Wavefunction and Laplace Moments

The reduced radial Dirac components $(G, F)$ of the $2s_{1/2}$ state take the polynomial-exponential form:

$$G(r) = \mathcal{N}^{-1/2} r^\gamma e^{-\lambda r}(1 + c r), \qquad F(r) = \mathcal{N}^{-1/2} r^\gamma e^{-\lambda r}(b + d r),$$

with coefficients determined by the coupled radial Dirac system

$$G' - \frac{G}{r} = \left(1 + E_{2s} + \frac{z}{r}\right)F, \qquad F' + \frac{F}{r} = \left(1 - E_{2s} - \frac{z}{r}\right)G:$$

$$b = -\frac{z}{1 + \gamma}, \qquad c = \frac{\lambda + (1 + E_{2s})b}{\gamma + \frac{z\lambda}{1 + E_{2s}}}, \qquad d = -\frac{\lambda c}{1 + E_{2s}}.$$

The unnormalized radial probability density is:

$$\rho(r) = G(r)^2 + F(r)^2 = r^{2\gamma} e^{-2\lambda r}\left[a_0 + a_1 r + a_2 r^2\right],$$

where $a_0 = 1 + b^2$, $a_1 = 2(c + bd)$, $a_2 = c^2 + d^2$. Its Laplace moments are elementary Gamma functions:

$$M_k(s) \equiv \int_0^\infty r^k e^{-(s - 2\lambda)r}\,\rho(r)\,dr = \sum_{m=0}^{2} a_m \frac{\Gamma(2\gamma + m + 1 + k)}{s^{2\gamma + m + 1 + k}},$$

with normalization $\mathcal{N} = M_0(2\lambda)$.

---

## 2. Exact Hellmann–Feynman Virial Identity

Because $V_{\mathrm{C}}(r) = -z/r$ enters the Dirac Hamiltonian linearly in $z$, the Hellmann–Feynman theorem gives:

$$\langle r^{-1} \rangle_{2s} = -\frac{d E_{2s}}{dz}.$$

Differentiating $E_{2s} = \sqrt{(1+\gamma)/2}$ using $d\gamma/dz = -z/\gamma$:

$$\frac{d E_{2s}}{dz} = \frac{1}{4 E_{2s}}\left(-\frac{z}{\gamma}\right) \implies \langle r^{-1} \rangle_{2s} = \frac{z}{4\gamma E_{2s}}.$$

In terms of the Laplace moments, this is the exact identity:

$$\frac{M_{-1}(2\lambda)}{M_0(2\lambda)} - \frac{z}{4\gamma E_{2s}} = 0.$$

Across all 768 dataset rows, the residual `virial_error` is bounded by $3.89 \times 10^{-16}$ ($Z_{\max}=82$) and $6.66 \times 10^{-16}$ ($Z_{\max}=92$), consistent with IEEE-754 double-precision rounding.

---

## 3. One-Loop Uehling Energy Shift and Virial $g$-Factor Functional

In natural units, the one-loop Uehling potential for a point nucleus of charge $z = Z_{\mathrm{eff}}\alpha$ is:

$$V_{\mathrm{Ueh}}(r) = -\frac{2\alpha z}{3\pi r} \int_1^\infty dt\,\frac{\sqrt{t^2-1}}{t^2}\left(1 + \frac{1}{2t^2}\right) e^{-2tr}.$$

Under the substitution $t = \cosh u$ ($u \in [0, \infty)$, $dt = \sinh u\,du$):

$$\frac{\sqrt{t^2-1}}{t^2}\left(1 + \frac{1}{2t^2}\right)dt = \tanh^2 u\left(1 + \frac{1}{2\cosh^2 u}\right)du \equiv K(u)\,du.$$

Evaluating the first-order expectation value yields the exact point-Coulomb one-loop Uehling energy shift:

$$\Delta E_{\mathrm{Ueh}}(2s) = \langle V_{\mathrm{Ueh}}(r) \rangle_{2s} = C \int_0^\infty du\,K(u)\,M_{-1}(2\lambda + 2\cosh u), \qquad C = -\frac{2\alpha z}{3\pi \mathcal{N}}.$$

Next, differentiate the Uehling kernel radially:

$$-r\frac{d}{dr}\left(\frac{e^{-2tr}}{r}\right) = \frac{1 + 2tr}{r}e^{-2tr}.$$

The virial $g$-factor functional computed by `solve.py` is therefore:

$$\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}(2s) = \frac{4}{3}\left\langle -r V_{\mathrm{Ueh}}'(r)\right\rangle_{2s} = \frac{4}{3}C \int_0^\infty du\,K(u)\left[M_{-1}(2\lambda + 2t) + 2t\,M_0(2\lambda + 2t)\right].$$

### Exact Small-$Z\alpha$ Expansion

Using the exact nonrelativistic $2s$ density limit $\rho(r)/(r^2\mathcal{N}) = \frac{z^3}{2}(1 - 2zr + \mathcal{O}(z^2 r^2))$ and the exact kernel moments

$$\beta_2 = \int_0^\infty \frac{K(u)}{\cosh^2 u}\,du = \frac{2}{5}, \qquad \beta_3 = \int_0^\infty \frac{K(u)}{\cosh^3 u}\,du = \frac{5\pi}{64},$$

direct expansion gives:

$$\Delta E_{\mathrm{Ueh}}(2s) = \frac{\alpha}{\pi}\frac{z^4}{n^3}\left[-\frac{4}{15} + \frac{5\pi}{48}z + \mathcal{O}(z^2\ln z)\right]_{n=2},$$

$$\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}(2s) = \frac{\alpha}{\pi}\frac{z^4}{n^3}\left[-\frac{16}{15} + \frac{5\pi}{9}z + \mathcal{O}(z^2\ln z)\right]_{n=2}.$$

Indeed, for a contact potential $V(\mathbf{r}) \propto \delta^{(3)}(\mathbf{r})$, $\langle -r V'(r)\rangle = 3\langle V(r)\rangle$, so $\frac{4}{3}\langle -r V'(r)\rangle = 4\langle V(r)\rangle$, which accounts for the exact leading ratio $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}} / \Delta E_{\mathrm{Ueh}} \to 4$ as $z \to 0$ ($-16/15 = 4 \times (-4/15)$). At $z = 0.004675$ ($j = 0$, $Z_{\max} = 82$), the dataset yields $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}} / \Delta E_{\mathrm{Ueh}} = 3.992343$.

> **Important Physics Caveat:** $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}$ is a local virial functional of the unperturbed $2s$ Dirac density. It reproduces the exact leading $\mathcal{O}(\alpha(Z\alpha)^4)$ electric-loop Uehling term $-\frac{16}{15}\frac{\alpha}{\pi}\frac{(Z\alpha)^4}{n^3}$ and gives an explicit $\mathcal{O}(\alpha(Z\alpha)^5)$ coefficient $+\frac{5\pi}{9}$, but for strong Coulomb fields it is **not** a substitute for the full all-orders relativistic perturbed-wavefunction calculation (and does **not** include the two-loop QED diagrams requested by `PC-015584`).

---

## 4. Audited Dataset Summary and Quadrature Convergence

The archive `data/` contains the 6 result files (`results_0.json.gz`–`results_5.json.gz`), `solve.py.gz`, and `problem.json.gz`, losslessly compressed with deterministic `gzip -9 -n` (`mtime = 0`) and indexed by SHA-256 digest in `data/manifest.json`. Each file contains 128 grid points $Z_{\mathrm{eff}} = Z_{\max}(j+1)/128$ ($j = 0, \dots, 127$; **768 total records**), using Gauss–Legendre quadrature on $u \in [0, 22]$ with $N = 128 \cdot 2^{\lfloor \mathrm{task}/2 \rfloor} \in \{128, 256, 512\}$.

| Ion grid | Tasks ($N=128,256,512$) | $E_{2s}(Z_{\max})$ | $g_{\mathrm{D}}(2s; Z_{\max})$ | $\Delta E_{\mathrm{Ueh}}(Z_{\max})$ ($N=512$) | $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}(Z_{\max})$ ($N=512$) | $\max\lvert\text{virial\_error}\rvert$ |
| --- | --- | --- | --- | --- | --- | --- |
| $Z_{\max}=82$ ($^{208}\mathrm{Pb}$) | `0, 2, 4` | `0.949002177786572` | `1.932002903715430` | `-1.658709860175175e-05` | `-4.826548287188482e-05` | `3.886e-16` |
| $Z_{\max}=92$ ($^{238}\mathrm{U}$) | `1, 3, 5` | `0.933041967605863` | `1.910722623474484` | `-3.387328852019717e-05` | `-9.330696332836802e-05` | `6.661e-16` |

Quadrature convergence across all 128 grid points:

| Ion grid | $\max\lvert\Delta E_{128}-\Delta E_{256}\rvert$ (rel) | $\max\lvert\Delta E_{256}-\Delta E_{512}\rvert$ (rel) | $\max\lvert\Delta g_{128}-\Delta g_{256}\rvert$ (rel) | $\max\lvert\Delta g_{256}-\Delta g_{512}\rvert$ (rel) |
| --- | --- | --- | --- | --- |
| $Z_{\max}=82$ | `7.793e-20` (`4.698e-15`) | `1.067e-18` (`6.439e-14`) | `2.439e-19` (`5.272e-15`) | `3.171e-18` (`6.590e-14`) |
| $Z_{\max}=92$ | `1.626e-19` (`4.882e-15`) | `2.209e-18` (`6.522e-14`) | `4.879e-19` (`5.485e-15`) | `6.153e-18` (`6.627e-14`) |

At $N=128$, the Gauss–Legendre integral on $u \in [0, 22]$ is already converged to $\sim 5 \times 10^{-15}$ relative error; the slightly larger difference between $N=256$ and $N=512$ ($\sim 6.5 \times 10^{-14}$ relative) reflects IEEE-754 rounding accumulation rather than truncation error.

### What Remains Open for `PC-015584`

The actual target of `PC-015584`—the complete one-electron two-loop QED correction ($\propto \alpha^2$, all orders in $Z\alpha$) for the $2s$ state of $^{208}\mathrm{Pb}^{79+}$ and $^{238}\mathrm{U}^{89+}$, including both two-loop self-energy (SESE) and all two-loop vacuum-polarization (VPVP, SEVP, S(VP)E) diagrams with finite nuclear size—is **not** computed in this dataset and remains open as stated in `problem.json`.

---

## 5. Verified References

1. A. V. Volotka, D. A. Glazov, V. M. Shabaev, I. I. Tupitsyn, and G. Plunien, *"Many-Electron QED Corrections to the $g$ Factor of Lithiumlike Ions,"* Physical Review Letters **112**, 253004 (2014). https://doi.org/10.1103/physrevlett.112.253004
2. H. Cakir, V. A. Yerokhin, N. S. Oreshkina, B. Sikora, I. I. Tupitsyn, C. H. Keitel, and Z. Harman, *"QED corrections to the $g$ factor of Li- and B-like ions,"* Physical Review A **101**, 062513 (2020). https://doi.org/10.1103/PhysRevA.101.062513
3. B. Sikora, V. A. Yerokhin, C. H. Keitel, and Z. Harman, *"Improved Bound-Electron $g$-Factor Theory through Complete Two-Loop QED Calculations,"* Physical Review Letters **134**, 123001 (2025). https://doi.org/10.1103/physrevlett.134.123001
4. J. Morgner, V. A. Yerokhin, C. M. König, F. Heiße, B. Tu, T. Sailer, B. Sikora, Z. Harman, J. R. Crespo López-Urrutia, C. H. Keitel, S. Sturm, and K. Blaum, *"Testing inter-electronic interaction in lithium-like tin,"* Science **388** (6750), 945–949 (2025). https://arxiv.org/abs/2505.24286
5. K. Pachucki, A. Czarnecki, U. D. Jentschura, and V. A. Yerokhin, *"Complete two-loop correction to the bound-electron $g$ factor,"* Physical Review A **72**, 022108 (2005). https://doi.org/10.1103/PhysRevA.72.022108
