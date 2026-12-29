# How old is the universe?

**Ponderfish · Episode 02**  |  [Watch Ponderfish](https://www.youtube.com/@askponderfish) · [Open the notebook](Age.ipynb) · [See the results](reference/run.txt)

A car passes you at 100 km/h. It started 100 km away. Has it been driving for an hour?

Only if its average speed was also 100 km/h. Now replace the car with a pair of galaxies. We know how quickly the gap is growing today. How do we work out what happened along the way?

This lab uses the public **Pantheon+ and SH0ES** measurements to constrain the expansion history and calculate an age for each of 50,000 possible universes. You can follow the maths, run the analysis or change the assumptions.

![The expansion histories sampled in the fit and the resulting age distribution compared with the Planck reference](reference/04_age.png)

**The result of this experiment is 12.46 billion years** with a central 68% interval of 12.22–12.70 billion years. This estimate depends on the supernova calibration, model and priors. Planck inferred about 13.8 billion years using observations of the cosmic microwave background and base ΛCDM. The usual term *Hubble tension* refers to the discrepancy in estimates of the present expansion rate. The age difference here also depends on the matter fraction.

## Run it locally

Download and extract the repository, then open a terminal in the folder containing this README. Python 3.12 is recommended. The experiment runs on a CPU. The first fit downloads about 34 MB of public data. Subsequent runs check the local files.

Try the two short examples first with `python intuition.py` or `py -3.12 intuition.py` on Windows. They use only the standard library.

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe lab.py
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

To explore the same analysis one cell at a time, run these commands in the same directory.

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements-notebook.txt
.\.venv\Scripts\python.exe -m jupyterlab Age.ipynb
```

### macOS or Linux

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python lab.py
python -m unittest discover -s tests -v
```

For the interactive version, use the same environment.

```bash
python -m pip install -r requirements-notebook.txt
python -m jupyterlab Age.ipynb
```

The notebook and script implement the same experiment. Start with the first cell and use Shift+Enter. Each run replaces the files in `results/`. Close any open output CSVs before rerunning. For the exact core package versions used for the reference run, install `requirements-tested.txt` in place of `requirements.txt`.

## Follow the film

| Film time | Where to look | What to try |
|---|---|---|
| 04:29 | [intuition.py](intuition.py) | Double the separation, then calculate the rewind time again. |
| 05:54 | Notebook §1 | Give three universes the same expansion rate today. |
| 16:34 | [intuition.py](intuition.py) | Sum the five journey times. Which 20 km takes longest? |
| 29:01 | §§2–3 | Inspect a calibrator, then one supernova in the Hubble flow. |
| 31:16 | §§3–5 | Predict magnitudes and look at the residuals. |
| 33:43 | §4 | Compare fits with and without Cepheid calibration. |
| 36:38 | §§5–6 | Draw joint samples and compute the age distribution. |
| 38:56 | §§7–8 | Separate the effects of expansion rate and matter fraction. |

## From a speed to a history

For galaxies following the cosmic expansion, the recession speed today is $v_0=H_0d_0$. Extending that speed unchanged into the past gives the same rewind time at every separation.

$$t_H=\frac{d_0}{v_0}=\frac{1}{H_0}$$

The equality tells us why this simple estimate works as a starting point. It does not identify a special location or establish a singularity. For a changing expansion speed we sum small intervals of time. With scale factor $a=1$ today and $H=\dot a/a$, the age is

$$t_0=\int_0^1\frac{da}{aH(a)}, \qquad H(a)=H_0\sqrt{\Omega_m a^{-3}+1-\Omega_m}.$$

The expression for $H(a)$ assumes a spatially flat universe with matter and a cosmological constant. We neglect radiation. The integral is finite at the early end because the integrand goes to zero as $\sqrt{a}$. The code checks its analytic solution against numerical integration.

| Assumed history at the same present rate of 70 km/s/Mpc | Age in billion years |
|---|---:|
| Constant expansion speed, $a$ proportional to time | 13.968 |
| Matter only | 9.312 |
| 30% matter, 70% cosmological constant | 13.467 |

## What goes into the fit?

1. Read the 1,701 light-curve records and retain all calibrators plus the rows with `zHD > 0.01`. This gives **1,657 rows**. There are 77 calibrator measurements and 1,580 other measurements. Some objects have multiple observations. Preserve the release ordering on both covariance axes.
2. Use the corrected apparent magnitude `m_b_corr`. For calibrators the prediction is the Cepheid host distance modulus `CEPH_DIST` plus the fitted absolute magnitude $M_B$. For the remaining objects use the luminosity distance $D_L$ in Mpc and predict $M_B+25+5\log_{10}(D_L)$. The calculation uses `zHD` in the integral and `zHEL` in the prefactor.

$$D_L=(1+z_{\rm HEL})\frac{c}{H_0}\int_0^{z_{\rm HD}}\frac{dz}{\sqrt{\Omega_m(1+z)^3+1-\Omega_m}}.$$

3. Evaluate that integral with 32-point Gauss–Legendre quadrature. Use the full statistical plus systematic covariance. Apply a Cholesky solve to the residuals and the design matrix so that correlated errors are included once.
4. At fixed matter fraction the magnitude model is linear in $M_B$ and $q=-5\log_{10}(H_0/70)$. Only non-calibrators carry the $q$ term. The two offsets have a conditional Gaussian posterior. Its covariance is constant across the grid, so the marginal grid weights are proportional to $\exp(-\Delta\chi^2/2)$. Without the calibrators only the combined brightness offset can be measured here.
5. Use a uniform matter grid from 0.020 to 0.800 inclusive in steps of 0.001, with flat priors on $M_B$ and $q$. The latter implies a log-uniform prior on $H_0$. Draw a grid point and then both offsets together. Repeat 50,000 times with seed 42. Preserve the correlations when calculating ages.

![Hubble diagram of corrected magnitudes and residuals against redshift](reference/03_hubble.png)

## Check your run

| Quantity | 16th percentile | Median | 84th percentile |
|---|---:|---:|---:|
| Expansion rate today, km/s/Mpc | 72.51 | 73.52 | 74.54 |
| Matter fraction | 0.315 | 0.332 | 0.350 |
| Absolute magnitude | −19.274 | −19.244 | −19.215 |
| Hubble time, Gyr | 13.12 | 13.30 | 13.48 |
| Cosmic age, Gyr | 12.22 | 12.46 | 12.70 |

The full fit has a minimum chi-square near 1452.016 for 1,654 nominal degrees of freedom. Minor differences in the last digits can arise from library versions. The [reference directory](reference/) includes the four figures, quantiles and console output. In `results/`, look for the joint draws in `posterior.csv`, the grid in `grid.csv`, the selected records in `measurements.csv` and the three illustrative histories in `expansion.csv`. The diagonal-only diagnostic deliberately ignores correlations. Use `intervals.csv` for the main result.

**A useful follow-up.** Set the matter fraction to 0.315. Changing only the expansion rate from 67.4 to 73.5 shortens the age from about 13.80 to 12.65 Gyr in this simplified model. Changing the matter fraction to 0.332 then brings it to 12.46 Gyr. These are illustrative substitutions. The Planck number is an external comparison. This exercise does not fit CMB spectra, refit the distance ladder or establish new physics.

## Data, verification and citations

The [download script](get_data.py) pins [this Pantheon+ and SH0ES release](https://github.com/PantheonPlusSH0ES/DataRelease/tree/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR) and validates both files against [SHA256SUMS](SHA256SUMS). The release team provides the measurements and covariance. Keep the source acknowledgements with any work you share.

- [Corrected light curves and Cepheid calibration](https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat)
- [Full statistical and systematic covariance](https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov)
- [Brout et al. (2022), The Pantheon+ Analysis](https://arxiv.org/abs/2202.04077)
- [Riess et al. (2022), SH0ES](https://arxiv.org/abs/2112.04510)
- [Planck Collaboration (2020), Cosmological parameters](https://arxiv.org/abs/1807.06209)
- [Episode imagery, data and visualisation credits](CREDITS.txt)

If downloads are unavailable, copy the two unmodified release files into `data/` or run `python get_data.py --from-dir PATH_TO_FILES`. Verify them with `python get_data.py --check`. Do not open and resave the inputs in spreadsheet software. A failed checksum means the local bytes differ from the reference.

Created by [Ponderfish](https://www.youtube.com/@askponderfish). The notebook is an educational implementation using the teams’ public products. Please cite the original researchers when using their data.
