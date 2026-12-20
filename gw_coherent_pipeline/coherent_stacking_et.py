import os
import numpy as np
import matplotlib.pyplot as plt

def dephased_log_bayes(delta_lnb0: float, sigma_phi: float) -> float:
    return delta_lnb0 * np.exp(-(sigma_phi**2))

def main() -> None:
    os.makedirs("figures", exist_ok=True)
    delta_lnb0 = 0.0695
    threshold = 5.0
    n_events = np.arange(1, 111)

    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=300)
    styles = [
        ("Hilbert-aligned ($\\sigma_\\varphi = 0.0$ rad, $N_{\\min}=72$)", 0.0, "-"),
        ("Moderate jitter ($\\sigma_\\varphi = 0.3$ rad, $N_{\\min}=79$)", 0.3, "--"),
        ("Strong jitter ($\\sigma_\\varphi = 0.5$ rad, $N_{\\min}=93$)", 0.5, "-."),
    ]
    for label, sig, ls in styles:
        inc = dephased_log_bayes(delta_lnb0, sig)
        ax.plot(n_events, n_events * inc, ls=ls, lw=2.2, label=label)

    ax.axhline(threshold, color="crimson", ls=":", lw=1.8, label="Detection threshold $\\ln B = 5.0$")
    ax.axvline(72, color="tab:blue", alpha=0.35, ls="--")
    ax.set_xlabel("Number of stacked BNS post-merger events $N$")
    ax.set_ylabel("Joint log-Bayes factor $\\ln B_{\\mathrm{joint}}(N)$")
    ax.set_title("Einstein Telescope Coherent Stacking & Phase Jitter Recovery")
    ax.set_xlim(1, 110)
    ax.set_ylim(0, 8.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5, loc="upper left")

    plt.tight_layout()
    out_path = os.path.join("figures", "fig2_et_coherent_stacking.png")
    plt.savefig(out_path)
    plt.close()
    print(f"[OK] Saved {out_path}")

if __name__ == "__main__":
    main()