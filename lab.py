# %% [markdown]
# # Ponderfish | How old is the universe?
# Work through the cells in order. Before running each plot, sketch your prediction. Our goal is a conditional age from calibrated supernova distances in flat matter + Λ cosmology. We start from published standardised light curves and Cepheid distance moduli. The first run verifies the two files and downloads any missing input from the pinned release.
# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.linalg import solve_triangular
from get_data import prepare

data = prepare()
out = Path("results")
out.mkdir(exist_ok=True)
plt.rcParams.update(
    {
        "figure.figsize": (9, 5.1),
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.prop_cycle": plt.cycler(color=["#15726d", "#c7521a", "#4653a2"]),
    }
)


def finish(name):
    plt.tight_layout()
    plt.savefig(out / (name + ".png"), dpi=180)
    if "get_ipython" in globals():
        plt.show()
    plt.close()


# %% [markdown]
# ## 1 · Same expansion rate, different ages
# Today a=1. Since H=(da/dt)/a, each interval contributes dt=da/(aH). For a flat universe with negligible radiation, H/H₀ = √(Ωₘ/a³ + 1−Ωₘ). Integrate back to a=0. Substituting u=a^(3/2) gives the analytic expression below. Compare with numerical quadrature. This extrapolation measures elapsed cosmic time within the model.
# %%
K = 3.085677581491367e19 / (365.25 * 86400 * 1e9)  # km per Mpc / seconds per Gyr


def age(h, m, a=1.0):
    # Flat matter + Lambda, including the matter-only limit.
    h, m, a = np.broadcast_arrays(
        np.asarray(h, float), np.asarray(m, float), np.asarray(a, float)
    )
    if np.any(h <= 0) or np.any((m <= 0) | (m > 1)) or np.any(a < 0):
        raise ValueError("Use H0 > 0, 0 < Omega_m <= 1 and a >= 0.")
    root = np.sqrt(1 - m)
    factor = np.arcsinh(root / np.sqrt(m) * a**1.5)
    ratio = np.divide(factor, root, out=np.array(a**1.5), where=root != 0)
    return (2 / 3) * K / h * ratio


def numeric(h, m):
    return K / h * quad(lambda a: np.sqrt(a / (m + (1 - m) * a**3)), 0, 1)[0]


for fraction in (0.10, 0.30, 0.332, 0.80, 1.0):
    assert np.isclose(age(70, fraction), numeric(70, fraction))
a = np.linspace(0, 1, 501)
for t, label in [
    (a * K / 70, "Coasting"),
    (2 * K / 210 * a**1.5, "Matter only"),
    (age(70, 0.3, a), "30% matter + 70% Λ"),
]:
    print(label, round(t[-1], 3), "Gyr")
    plt.plot(t - t[-1], a, label=label)
plt.xlabel("Time relative to today (Gyr)")
plt.ylabel("Scale factor")
plt.legend()
finish("01_histories")
pd.DataFrame(
    {
        "a": a,
        "coasting_Gyr": a * K / 70,
        "matter_Gyr": 2 * K / 210 * a**1.5,
        "flat_30_70_Gyr": age(70, 0.3, a),
    }
).to_csv(out / "expansion.csv", index=False)
# %% [markdown]
# ## 2 · Audit the observations
# Keep repeated observations. Their covariance matters. The first covariance entry contains the dimension. Mask BOTH axes in release order. Never add the diagonal errors again. zHD is the corrected redshift for the distance integral. zHEL sets the observed wavelength factor. Avoid MU_SH0ES, which already carries a calibration.
# %%
d = pd.read_csv(data / "Pantheon+SH0ES.dat", sep=r"\s+", dtype={"CID": str})
raw = np.loadtxt(data / "Pantheon+SH0ES_STAT+SYS.cov")
n = len(d)
assert raw[0] == n == 1701
C = raw[1:].reshape(n, n)
keep = ((d.zHD > 0.01) | (d.IS_CALIBRATOR == 1)).to_numpy()
s = d[keep].reset_index(drop=True)
C = C[np.ix_(keep, keep)]
cal = s.IS_CALIBRATOR.to_numpy() == 1
print("Input, retained, calibrator light curves:", n, len(s), cal.sum())
print(s[["CID", "zHD", "zHEL", "m_b_corr", "CEPH_DIST", "IS_CALIBRATOR"]].head())
print("Largest covariance asymmetry", abs(C - C.T).max())
assert np.allclose(C, C.T, atol=1e-6)
C = (C + C.T) / 2
# %% [markdown]
# ## 3 · Predict what the telescope measures
# For each non-calibrator, D_L = (1+zHEL)c/H₀ times the integral of 1/E from zero to zHD. Use 32-point Gauss–Legendre quadrature. For calibrators use the independent host modulus instead. The magnitude model is base + M_B + q × I(non-calibrator), where q = −5 log₁₀(H₀/70). The reference 70 cancels when q is fitted.
# %%
flow = ~cal
z = s.zHD.to_numpy()[flow]
zh = s.zHEL.to_numpy()[flow]
obs = s.m_b_corr.to_numpy()
x, w = np.polynomial.legendre.leggauss(32)
u = (1 + z[:, None] * (x + 1) / 2) ** 3 - 1


def base(m):
    b = s.CEPH_DIST.to_numpy(dtype=float, copy=True)
    dist = (1 + zh) * 299792.458 / 70 * z / 2 * np.sum(w / np.sqrt(1 + m * u), axis=1)
    b[flow] = 25 + 5 * np.log10(dist)
    return b


# Try changing H0 and compensating M_B. Why are the predictions identical?
for h in [65, 80]:
    M = -19.3 + 5 * np.log10(h / 70)
    print(
        h, M, "first predicted magnitude", base(0.3)[flow][0] + M - 5 * np.log10(h / 70)
    )
# %% [markdown]
# ## 4 · Fit the full covariance without a long MCMC run
# At fixed Ωₘ both offsets are linear. Write C = LLᵀ and solve Lr = observed − base. Apply the same operation to the design matrix X. Then χ² is the squared Euclidean length of r − Xβ in whitened coordinates. Conditional on Ωₘ, β=(M_B,q) is Gaussian with covariance (XᵀX)⁻¹. The Gaussian integration factor is constant across the grid because X and C are fixed. Use a uniform Ωₘ grid and flat priors on the two offsets (log-uniform H₀). Without calibrators fit only one combined intercept. Never invert the large covariance.
# %%
grid = np.linspace(0.02, 0.8, 781)
B = np.column_stack([base(m) for m in grid])


def fit(mask, cov=C):
    L = np.linalg.cholesky(cov[np.ix_(mask, mask)])
    X = np.column_stack((np.ones(len(s)), flow))[mask]
    if not cal[mask].any():
        X = X[:, :1]
    X = solve_triangular(L, X, lower=True)
    R = solve_triangular(L, (obs[:, None] - B)[mask], lower=True)
    V = np.linalg.inv(X.T @ X)
    beta = V @ X.T @ R
    chi = np.sum((R - X @ beta) ** 2, axis=0)
    p = np.exp(-0.5 * (chi - chi.min()))
    return beta, V, p / p.sum(), chi


allrows = np.ones(len(s), bool)
beta, V, p, chi = fit(allrows)
_, _, uncal, _ = fit(flow)
assert np.isclose(p.sum(), 1.0) and np.isfinite(p).all()
print("Minimum χ², nominal dof", chi.min(), len(s) - 3)
print("Grid edge mass", p[:5].sum() + p[-5:].sum())
plt.plot(grid, p / np.diff(grid)[0], label="Calibrated")
plt.plot(grid, uncal / np.diff(grid)[0], label="Supernovae alone")
plt.xlabel("Matter fraction")
plt.ylabel("Posterior density")
plt.legend()
finish("02_calibration")


# %% [markdown]
# ## 5 · Propagate joint uncertainties
# Draw Ωₘ, then sample the corresponding two offsets together. Never combine independently shuffled H₀ and Ωₘ samples. The age uncertainty below is conditional on this dataset, covariance, priors and cosmology.
# %%
def draw(beta, V, p, seed=42):
    rng = np.random.default_rng(seed)
    i = rng.choice(len(grid), 50000, p=p)
    M, q = beta[:, i] + np.linalg.cholesky(V) @ rng.normal(size=(2, len(i)))
    h = 70 * 10 ** (-q / 5)
    m = grid[i]
    return pd.DataFrame(
        dict(H0=h, Omega_m=m, M_B=M, Hubble_Gyr=K / h, age_Gyr=age(h, m))
    )


post = draw(beta, V, p)
post.quantile([0.16, 0.5, 0.84]).to_csv(out / "intervals.csv", index_label="quantile")
print(post.quantile([0.16, 0.5, 0.84]).round(4))
post.to_csv(out / "posterior.csv", index=False)
pd.DataFrame(dict(Omega_m=grid, weight=p, chi2=chi)).to_csv(
    out / "grid.csv", index=False
)
j = chi.argmin()
pred = B[:, j] + beta[0, j] + flow * beta[1, j]
table = s[["CID", "zHD", "zHEL", "IS_CALIBRATOR", "m_b_corr"]].copy()
table["release_index"] = np.flatnonzero(keep)
table["prediction"] = pred
table["residual_mag"] = obs - pred
table.to_csv(out / "measurements.csv", index=False)
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(9, 6), height_ratios=[2, 1])
idx = z.argsort()
ax[0].scatter(z, obs[flow], s=4, alpha=0.4)
ax[0].plot(z[idx], pred[flow][idx], color="coral")
ax[0].set_ylabel("Corrected B magnitude")
ax[0].invert_yaxis()
ax[1].scatter(z, (obs - pred)[flow], s=4, alpha=0.4)
ax[1].axhline(0, color="coral")
ax[1].set(xscale="log", xlabel="Corrected redshift", ylabel="Residual (mag)")
finish("03_hubble")
# %% [markdown]
# ## 6 · What age follows from these observations?
# Compare with the Planck CMB base ΛCDM age near 13.8 Gyr only after fitting. The vertical line is a published benchmark. We do not fit the CMB spectra here. The small radiation and neutrino corrections omitted here matter for precision CMB work.
# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for h, m in post[["H0", "Omega_m"]].head(300).values:
    ax[0].plot(age(h, m, a) - age(h, m), a, alpha=0.035, color="teal")
ax[0].set(xlabel="Time relative to today (Gyr)", ylabel="Scale factor")
ax[1].hist(post.age_Gyr, bins=55, color="teal", density=True)
ax[1].axvline(13.8, color="coral", label="Planck reference")
ax[1].set(xlabel="Age (Gyr)", ylabel="Posterior density")
ax[1].legend()
finish("04_age")
# %% [markdown]
# ## 7 · Deliberately break the analysis
# Keep the same observations but pretend all errors are independent. Compare interval widths. Use this comparison only as a diagnostic. Next try a finer grid (update the density plot spacing too) or a different lower redshift cut, retaining the calibrators. Document which conclusions change.
# %%
bad = draw(*fit(allrows, np.diag(C.diagonal()))[:3])
print("Diagnostic only: diagonal covariance")
bad.quantile([0.16, 0.5, 0.84]).to_csv(
    out / "diagonal_only.csv", index_label="quantile"
)
print(bad.quantile([0.16, 0.5, 0.84]).round(4))
# %% [markdown]
# ## 8 · What changes if you keep the matter fraction fixed?
# Separate two contributions to the age difference. First hold the matter fraction at 0.315 while changing only the expansion rate. Then change the matter fraction as well. These are illustrative inputs in the same radiation-free formula. The first line is only an approximation to the full Planck model.
# %%
for h, m in [(67.4, 0.315), (73.5, 0.315), (73.5, 0.332)]:
    print(f"H0 = {h:.1f}   Omega_m = {m:.3f}   age = {age(h,m):.3f} Gyr")
# %% [markdown]
# ## Research record
# [Data and likelihood](https://github.com/PantheonPlusSH0ES/DataRelease) · [Brout et al.](https://arxiv.org/abs/2202.04077) · [Riess et al.](https://arxiv.org/abs/2112.04510) · [Planck VI](https://arxiv.org/abs/1807.06209).
# Try varying one assumption at a time. A discrepancy does not establish a new age or new physics. Compare calibration, expansion model and systematic uncertainties first.
