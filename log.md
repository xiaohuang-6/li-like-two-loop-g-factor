# Verification Log — PC-015584

- Compressed 8 source artifacts (`problem.json`, `solve.py`, `results_0.json`–`results_5.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts and unreferenced logs from the repository.
- Derived exact point-Coulomb Dirac $2s_{1/2}$ eigenstate, Breit $g$-factor, Hellmann–Feynman virial identity $\langle r^{-1}\rangle_{2s} = z/(4\gamma E_{2s})$, Laplace-moment representation of $V_{\mathrm{Ueh}}$ and $-rV_{\mathrm{Ueh}}'$, and exact small-$Z\alpha$ expansion coefficients (`-4/15`, `+5pi/48` for $\Delta E_{\mathrm{Ueh}}$; `-16/15`, `+5pi/9` for $\Delta g_{\mathrm{Ueh}}^{\mathrm{vir}}$).
- Explicitly flagged scope boundary: the dataset contains only one-loop Uehling point-Coulomb baseline quantities, not the two-loop QED diagrams requested by `PC-015584`.
- Built pure-stdlib verifier `verify.py` checking exact `fractions.Fraction` Taylor series, manifest SHA-256 digests, all 768 dataset rows against 50-digit `Decimal` Dirac values, independent pure-stdlib Gauss–Legendre quadrature, quadrature convergence across $N=128,256,512$, and 12/12 fail-closed tamper tests.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
