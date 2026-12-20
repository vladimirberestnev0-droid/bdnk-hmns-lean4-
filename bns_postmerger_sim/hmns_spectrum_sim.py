import os
import numpy as np
import matplotlib.pyplot as plt

def kubo_derived_kappa(tau1: float, tau2: float) -> float:
    assert 0.0 < tau1 < tau2
    return tau1 * (tau2 - tau1)

def main() -> None:
    os.makedirs("figures", exist_ok=True)
    f0_hz, gamma0_hz = 2800.0, 180.0
    omega0, gamma0 = 2 * np.pi * f0_hz, 2 * np.pi * gamma0_hz
    tau1, tau2 = 0.02e-3, 0.50e-3
    kappa_eff = kubo_derived_kappa(tau1, tau2)

    phi_sq = 1.0 + kappa_eff * omega0**2
    gamma_eff = gamma0 * phi_sq
    assert gamma_eff < omega0

    f_std = np.sqrt(omega0**2 - gamma0**2) / (2 * np.pi)
    f_hmns = np.sqrt(omega0**2 - gamma_eff**2) / (2 * np.pi)

    freqs = np.linspace(1500.0, 4000.0, 2000)
    omegas = 2 * np.pi * freqs
    visc_ratio = (1.0 + omegas**2 * tau1 * tau2) / (1.0 + omegas**2 * tau1**2)
    quad_approx = 1.0 + kappa_eff * omegas**2

    lor_std = gamma0 / (gamma0**2 + (omegas - 2 * np.pi * f_std) ** 2)
    lor_hmns = gamma_eff / (gamma_eff**2 + (omegas - 2 * np.pi * f_hmns) ** 2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3), dpi=300)
    ax1.plot(freqs / 1e3, visc_ratio, lw=2.2, label=r"Exact Kubo $\mathrm{Re}\,G(\omega)/\eta_0$")
    ax1.plot(freqs / 1e3, quad_approx, "--", lw=1.8, label=r"Quadratic bound $1 + \kappa_{\mathrm{eff}}\omega^2$")
    ax1.axvline(f0_hz / 1e3, color="gray", ls=":", label=r"$f_0 = 2.8$ kHz")
    ax1.set_xlabel("Frequency $f$ [kHz]")
    ax1.set_ylabel(r"Renormalization factor $\varphi^2(\omega)$")
    ax1.set_title("(a) Two-Scale Kubo Memory Kernel")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8.5)

    ax2.plot(freqs / 1e3, lor_std / np.max(lor_std), lw=2.2, label=f"Standard GR ($f_{{peak}}={f_std:.0f}$ Hz)")
    ax2.plot(freqs / 1e3, lor_hmns / np.max(lor_std), lw=2.2, label=f"Causal BDNK+Kubo ($f_{{peak}}={f_hmns:.0f}$ Hz)")
    ax2.set_xlabel("Frequency $f$ [kHz]")
    ax2.set_ylabel("Normalized PSD $L(\\omega)$")
    ax2.set_title("(b) HMNS Post-Merger Peak Shift & Broadening")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8.5)

    plt.tight_layout()
    out_path = os.path.join("figures", "fig1_hmns_spectrum_kubo.png")
    plt.savefig(out_path)
    plt.close()
    print(f"[OK] Saved {out_path} (f_std={f_std:.2f} Hz -> f_hmns={f_hmns:.2f} Hz)")

if __name__ == "__main__":
    main()