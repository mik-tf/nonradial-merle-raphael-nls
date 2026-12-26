# The Merle-Raphaël Spectral Property beyond dimension ten: a sharp repair and the count of nonradial obstructions

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-26. (DOI: [10.5281/zenodo.25643735](https://doi.org/10.5281/zenodo.25643735))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643735.svg)](https://doi.org/10.5281/zenodo.25643735)

We study what is missing from the Merle-Raphaël Spectral Property above dimension 10: a sharp quadrupole repair in dimensions 11 and 12, and the exact asymptotic count of nonradial obstructions in high dimension.

## Main results

- **Sharp repair in dimensions 11 and 12 (Theorem 1):** Requiring the real part of the perturbation to be orthogonal to the `(d - 1)(d + 2)/2` quadrupole moments `(y_i y_j - (delta_{ij}/d)|y|^2)Q` restores the Spectral Property with explicit coercivity constants `delta = 1/100` for `d = 11` and `delta = 1/500` for `d = 12` (certified with `delta = 10^{-6}` as well), and no smaller number of extra linear conditions suffices.
- **Range of repair (Corollary 1):** Together with the known cutoff `d <= 10` for the classical conditions and the radial failure for `d >= 13`, the quadrupole repair extends the Spectral Property to `d = 11, 12`, while for `d >= 13` radial functions already violate it.
- **High-dimension obstruction count (Theorem 2):** Proved by hand: up to `o(d)`, the negative directions lie in spherical-harmonic degrees `l <= lambda_* d` with `lambda_* = sqrt(8/27) - 1/2 = 0.0443...` (and for `d >= 1000`, every degree `l >= lambda_* d + 86` is free of them), so the minimal codimension needed to restore coercivity grows as `exp((h + o(1))d)` with `h = (1 + lambda_*) ln(1 + lambda_*) - lambda_* ln(lambda_*) = 0.1834...`.
- **Certificate and checks:** Verified by a zero-libm IEEE-754 binary64 C99 interval certifier (`code/repair_cert.c`, byte-identical at `-O0` and `-O2`), a 75-digit `mpmath` cross-check (`code/crosscheck_mpmath.py`, 18 quantities per dimension), 8 damaged-version sabotage tests (`code/sabotage.sh`), a 60-digit hand-constant and table check (`code/check_numbers.py`), and a 9,247-point boundary scan (`code/boundary_scan.py`).

## Contents

- `nonradial-merle-raphael-nls.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figures (`intro/figures/`).
- `figures/`: the manuscript figures (`count.png`, `thresholds.png`, `well.png`) and plotting scripts (`make_figures.py`, `style.py`).
- `code/`: C99 interval certifier (`repair_cert.c`, `ivtm.h`), verification scripts (`run_all.sh`, `sabotage.sh`, `crosscheck.sh`, `crosscheck_mpmath.py`, `check_numbers.py`, `boundary_scan.py`, `landscape_float.py`, `sectors_float.py`), and `run_all.txt`.
- `results/`: archived certificate transcripts (`build_record.txt`, `results/cases/`, `crosscheck_mpmath.txt`, `sabotage.txt`, `sectors_float.json`, `residual_risk_audit_2026-12-25.txt`).
- `PROVENANCE.md`: timeline and authorship record.
- `SHA256SUMS`: SHA-256 manifest of the paper files and outputs.

## Verification

On x86-64 Linux with `gcc` (13.3.0), `objdump`, `readelf`, and Python 3 (with `mpmath`):

```bash
bash code/run_all.sh BUILD_DIR
bash code/sabotage.sh BUILD_DIR
bash code/crosscheck.sh BUILD_DIR
python3 code/check_numbers.py full
python3 code/boundary_scan.py
```

`code/run_all.sh` compiles `code/repair_cert.c` at `-O0` and `-O2` with `-std=c99 -msse2 -mfpmath=sse -mno-fma -ffp-contract=off -frounding-math -fno-fast-math -fno-builtin -fexcess-precision=standard`, inspects the binaries for zero FMA, zero hardware square root, zero x87, and zero `libm`, runs all four certified cases plus the `d = 13` negative control, and confirms byte-identical `-O0` and `-O2` outputs matching `results/`.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
