# PC-015584: Exact Point-Coulomb Dirac 2s Baseline and One-Loop Uehling Virial Audit

Audited, machine-verified **one-loop baseline** contribution associated with Physics Commons problem **`PC-015584`** (*All-orders one-electron two-loop $g$-factor correction for heavy lithiumlike ions*).

> **Honest Scope Notice:** The underlying computation (`solve.py`, `results_0.json`–`results_5.json`) evaluates **only** the exact point-Coulomb Dirac $2s_{1/2}$ eigenstate, Breit $g$-factor, one-loop Uehling energy shift $\Delta E_{\mathrm{Ueh}}(2s)$, and one-loop Uehling virial $g$-factor functional $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}(2s) = \frac{4}{3}\langle -r V_{\mathrm{Ueh}}'(r)\rangle_{2s}$. It does **not** compute two-loop QED diagrams, one-loop self-energy, Wichmann–Kroll vacuum polarization, or finite nuclear size effects.

## Summary of Verified Results

1. **Exact point-Coulomb Dirac $2s_{1/2}$ & Breit $g$-factor:**
   - Verified exact rational series through $(Z\alpha)^8$ in `fractions.Fraction`:
     $E_{2s}(z) = 1 - \frac{z^2}{8} - \frac{5z^4}{128} - \frac{21z^6}{1024} - \frac{429z^8}{32768} - \cdots$,
     $g_{\mathrm{D}}(2s; z) = 2 - \frac{z^2}{6} - \frac{5z^4}{96} - \frac{7z^6}{256} - \frac{143z^8}{8192} - \cdots$.
   - Verified all **768** dataset rows against 50-digit `Decimal` values and the exact Hellmann–Feynman virial identity $\langle r^{-1}\rangle_{2s} = z/(4\gamma E_{2s})$ (`max |virial_error| = 3.886e-16` for $Z_{\max}=82$, `6.661e-16` for $Z_{\max}=92$).
2. **One-loop Uehling Laplace-moment evaluation and small-$Z\alpha$ limits:**
   - $\Delta E_{\mathrm{Ueh}}(2s) = \frac{\alpha}{\pi}\frac{z^4}{8}\left[-\frac{4}{15} + \frac{5\pi}{48}z + \mathcal{O}(z^2\ln z)\right]$.
   - $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}(2s) = \frac{\alpha}{\pi}\frac{z^4}{8}\left[-\frac{16}{15} + \frac{5\pi}{9}z + \mathcal{O}(z^2\ln z)\right]$.
   - Endpoints ($N=512$, $\alpha^{-1} = 137.035999$):
     - $Z=82$: $E_{2s} = 0.949002177786572$, $g_{\mathrm{D}} = 1.932002903715430$, $\Delta E_{\mathrm{Ueh}} = -1.658709860175175\times 10^{-5}$, $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}} = -4.826548287188482\times 10^{-5}$.
     - $Z=92$: $E_{2s} = 0.933041967605863$, $g_{\mathrm{D}} = 1.910722623474484$, $\Delta E_{\mathrm{Ueh}} = -3.387328852019717\times 10^{-5}$, $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}} = -9.330696332836802\times 10^{-5}$.
3. **Quadrature convergence ($N = 128, 256, 512$):**
   - Already converged to $\sim 5 \times 10^{-15}$ relative error at $N = 128$; $\max\lvert\Delta E_{256}-\Delta E_{512}\rvert/\lvert\Delta E_{512}\rvert \approx 6.5 \times 10^{-14}$.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

## Repository Contents

- `proof.md` — complete analytical derivations, audited dataset summary, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `candidate.json` — machine-readable summary of verified endpoints and exact coefficients
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized verification trace
