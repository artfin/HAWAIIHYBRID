#!/usr/bin/env python3
"""Plot HAWAIIHYBRID outputs; all response calculations remain in driver.exe."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("directory", type=Path)
p.add_argument("--kappa", type=int, default=1)
p.add_argument("--legacy", type=Path, help="Historical driver spectral file; plotted with its original intensity units")
p.add_argument("--output", type=Path, default=Path("nmz-diagnostics.png"))
a = p.parse_args()
with (a.directory / "connected.nmz").open() as f:
    if f.readline().strip() != "HAWAII_NMZ 1 au scattering connected_origin_raw":
        raise ValueError("Unsupported NMZ file version/units")
    k, lags, blocks, dt, temperature, radius, escape = map(float, f.readline().split())
    k, lags, blocks = int(k), int(lags), int(blocks)
    provenance = f.readline().strip()
    n = 2 * k + 1
    channel = np.array([list(map(float, f.readline().split())) for _ in range(n)])
    counts = np.array([list(map(float, f.readline().split())) for _ in range(blocks)])
    balance = np.array([list(map(float, f.readline().split())) for _ in range(blocks * n)])
    static = np.array([list(map(float, f.readline().split())) for _ in range(blocks * n * n)])
    q = np.loadtxt(f).reshape(blocks, lags, n, n, 2)
if not 1 <= a.kappa <= k:
    raise ValueError("Requested kappa outside saved channels")
c = q[..., 0] + 1j * q[..., 1]
values = c[:, :, a.kappa, a.kappa].sum(axis=0) / counts[:, 1].sum() / channel[a.kappa, 2]
t = np.arange(lags) * dt
fig, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
axes[0, 0].plot(t * 2.4188843265864e-5, values.real, label="Re a")
axes[0, 0].plot(t * 2.4188843265864e-5, values.imag, label="Im a")
axes[0, 0].set(xlabel="Lag (ps)", ylabel="Connected coefficient (bohr³)")
axes[0, 0].legend()
axes[0, 1].plot(t[1:] * 2.4188843265864e-5, -np.diff(values.real) / dt, label="Re slope")
axes[0, 1].plot(t[1:] * 2.4188843265864e-5, -np.diff(values.imag) / dt, label="Im slope")
axes[0, 1].set(xlabel="Lag (ps)", ylabel="−Δa/Δt (bohr³/atomic time)")
axes[0, 1].legend()
files = sorted(a.directory.glob(f"R{a.kappa-1}-*.txt"))
for path in files:
    data = np.loadtxt(path)
    if data.ndim != 2 or data.shape[1] != 5:
        continue
    axes[0, 2].plot(data[:, 0], data[:, 3], label=path.stem + " Re")
    axes[0, 2].plot(data[:, 0], data[:, 4], linestyle="--", label=path.stem + " Im")
    axes[1, 0].plot(data[:, 0], data[:, 1], label=path.stem)
    axes[1, 0].fill_between(data[:, 0], data[:, 1] - data[:, 2], data[:, 1] + data[:, 2], alpha=.12)
axes[0, 2].set(xlabel="Detuning (cm⁻¹)", ylabel="Memory (bohr³/atomic time)")
axes[1, 0].set(xlabel="Detuning (cm⁻¹)", ylabel="Profile per cm⁻¹")
if files:
    axes[0, 2].legend(fontsize=6)
    axes[1, 0].legend(fontsize=7)
balance = balance.reshape(blocks, n, 3)
axes[1, 1].bar(np.arange(1, k + 1) - .18, balance[:, 1:k+1, 1].sum(axis=0), .36, label="Incoming")
axes[1, 1].bar(np.arange(1, k + 1) + .18, balance[:, 1:k+1, 2].sum(axis=0), .36, label="Outgoing")
axes[1, 1].set(xlabel="κ = J+1", ylabel="Encounter counts")
axes[1, 1].legend()
if a.legacy:
    old = np.loadtxt(a.legacy)
    axes[1, 2].plot(old[:, 0], old[:, 1])
    axes[1, 2].set(xlabel="Wavenumber (cm⁻¹)", ylabel="Historical calibrated spectral function")
else:
    axes[1, 2].axis("off")
    axes[1, 2].text(0, .9, f"Scattering only; T={temperature:g} K\nR₀={radius:g}, escape radius ≥{escape:g} bohr\nSuccessful: {int(counts[:, 1].sum())}\nFailed: {int(counts[:, 2].sum())}\nUnresolved: {int(counts[:, 3].sum())}\n\nCheck sampling, tail fits, regulator,\ngrid resolution and boundary convergence.\nA smoke run is not a linewidth prediction.", va="top")
incoming = int(balance[:, a.kappa, 1].sum())
outgoing = int(balance[:, a.kappa, 2].sum())
fig.suptitle(f"CO–Ar NMZ diagnostics: R({a.kappa-1}); {int(counts[:, 1].sum())} encounters, channel counts {incoming} → {outgoing}\nConvergence must be established before linewidth interpretation")
if incoming == outgoing == 0:
    axes[1, 0].set_title("Unobserved channel: regulator-only response", color="darkred")
fig.savefig(a.output, dpi=160)
print(a.output.resolve())
