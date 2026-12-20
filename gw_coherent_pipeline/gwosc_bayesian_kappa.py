import glob, os, h5py
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt, welch
from scipy.signal.windows import tukey
from scipy.special import i0e

CACHE_DIR = os.environ.get("GWOSC_CACHE_DIR", r"C:\Users\WB\Desktop\NavierStokesMathlib\simulations\cache")

def find_clean_offset(filepath: str, duration_sec: float = 64.0) -> tuple[float, float]:
    with h5py.File(filepath, "r") as f:
        ds = f["strain"]["Strain"]
        fs = 1.0 / float(ds.attrs["Xspacing"])
        total_sec = int(len(ds) / fs)
        need_sec = int(np.ceil(duration_sec))
        for sec in range(100, total_sec - need_sec - 10, 32):
            seg = np.asarray(ds[int(sec * fs) : int((sec + need_sec) * fs)], dtype=np.float64)
            if not np.any(np.isnan(seg)) and np.std(seg) > 0.0:
                return float(sec), fs
    raise RuntimeError(f"No clean segment in {filepath}")

def load_gwosc_segment(filepath: str, offset_sec: float, duration_sec: float) -> tuple[np.ndarray, float, float]:
    with h5py.File(filepath, "r") as f:
        ds = f["strain"]["Strain"]
        fs = 1.0 / float(ds.attrs["Xspacing"])
        gps = float(f["meta"]["GPSstart"][()])
        i0 = int(offset_sec * fs)
        data = np.asarray(ds[i0 : i0 + int(duration_sec * fs)], dtype=np.float64)
    return data, fs, gps + offset_sec

def whiten_strain(raw_64s: np.ndarray, fs: float, f_low: float = 400.0, f_high: float = 2000.0):
    n, dt = len(raw_64s), 1.0 / fs
    win = tukey(n, alpha=0.05)
    f_psd, psd = welch(raw_64s * win, fs=fs, nperseg=int(fs * 2.0))
    psd = np.maximum(psd, 1e-52)
    freqs = np.fft.rfftfreq(n, d=dt)
    asd = np.sqrt(np.interp(freqs, f_psd, psd) / (2.0 * dt))
    w_ts = np.fft.irfft(np.fft.rfft(raw_64s * win) / asd, n=n)
    sos = butter(8, [f_low, f_high], btype="bandpass", fs=fs, output="sos")
    return sosfiltfilt(sos, w_ts), f_psd, psd

def whiten_template(tmpl: np.ndarray, fs: float, f_psd: np.ndarray, psd: np.ndarray, f_low: float = 400.0, f_high: float = 2000.0):
    n, dt = len(tmpl), 1.0 / fs
    freqs = np.fft.rfftfreq(n, d=dt)
    asd = np.sqrt(np.interp(freqs, f_psd, psd) / (2.0 * dt))
    t_w = np.fft.irfft(np.fft.rfft(tmpl) / asd, n=n)
    sos = butter(8, [f_low, f_high], btype="bandpass", fs=fs, output="sos")
    return sosfiltfilt(sos, t_w)

def hmns_quadrature_raw(n_samples: int, fs: float, f0_hz: float, gamma0_hz: float, kappa_ms2: float):
    t = np.arange(n_samples, dtype=np.float64) / fs
    omega0, gamma0 = 2.0 * np.pi * f0_hz, 2.0 * np.pi * gamma0_hz
    phi_sq = 1.0 + (kappa_ms2 * 1e-6) * omega0**2
    gamma_eff = gamma0 * phi_sq
    if gamma_eff >= omega0:
        return np.zeros_like(t), np.zeros_like(t), phi_sq
    omega_hmns = np.sqrt(omega0**2 - gamma_eff**2)
    t_shift = np.maximum(t - 0.5, 0.0)
    mask = (t >= 0.5).astype(np.float64)
    env = mask * (1.0 - np.exp(-t_shift / 0.0005)) * np.exp(-gamma_eff * t_shift)
    return env * np.cos(omega_hmns * t_shift), env * np.sin(omega_hmns * t_shift), phi_sq
def run_real_gwosc_scan() -> None:
    h1_files = sorted(glob.glob(os.path.join(CACHE_DIR, "H-H1_GWOSC_O2_4KHZ_R1-*-4096.hdf5")))
    l1_files = sorted(glob.glob(os.path.join(CACHE_DIR, "L-L1_GWOSC_O2_4KHZ_R1-*-4096.hdf5")))
    if not h1_files or not l1_files:
        print('[SKIP] GWOSC HDF5 cache not found; skipping O2 scan in CI.')
        return
    pairs = list(zip(h1_files, l1_files)) * 3
    kappa_grid = np.linspace(0.0, 0.030, 31)
    f0_hz, gamma0_hz, n_2s = 1650.0, 35.0, int(4096 * 2.0)

    raw_templates = {k: hmns_quadrature_raw(n_2s, 4096.0, f0_hz, gamma0_hz, k) for k in kappa_grid}
    kappa_true = 0.018
    idx_true = int(np.argmin(np.abs(kappa_grid - kappa_true)))
    h0_tr, h90_tr, _ = hmns_quadrature_raw(n_2s, 4096.0, f0_hz, gamma0_hz, kappa_true)

    num_null, num_inj, den_norm = np.zeros_like(kappa_grid), np.zeros_like(kappa_grid), np.zeros_like(kappa_grid)
    rice_logl_inj = np.zeros_like(kappa_grid)
    rng = np.random.default_rng(42)
    amp_inj, rice_factor = 2.0e-21, np.sqrt(0.5 * np.pi)

    for idx, (f_h1, f_l1) in enumerate(pairs):
        off_h1, fs = find_clean_offset(f_h1, 64.0)
        off_l1, _ = find_clean_offset(f_l1, 64.0)
        off_h1 += (idx // 6) * 128.0
        off_l1 += (idx // 6) * 128.0

        raw64_h1, _, _ = load_gwosc_segment(f_h1, off_h1, 64.0)
        raw64_l1, _, _ = load_gwosc_segment(f_l1, off_l1, 64.0)
        w64_h1, pf_h1, psd_h1 = whiten_strain(raw64_h1, fs)
        w64_l1, pf_l1, psd_l1 = whiten_strain(raw64_l1, fs)

        i_mid = int(30.0 * fs)
        d_h1_w, d_l1_w = w64_h1[i_mid : i_mid + n_2s], w64_l1[i_mid : i_mid + n_2s]
        phi_rand = rng.uniform(0.0, 2.0 * np.pi)
        inj_raw = amp_inj * (np.cos(phi_rand) * h0_tr + np.sin(phi_rand) * h90_tr)
        d_h1_inj_w = d_h1_w + whiten_template(inj_raw, fs, pf_h1, psd_h1)
        d_l1_inj_w = d_l1_w + whiten_template(inj_raw, fs, pf_l1, psd_l1)

        for k_i, kap in enumerate(kappa_grid):
            h0_r, h90_r, _ = raw_templates[kap]
            h0_h1, h90_h1 = whiten_template(h0_r, fs, pf_h1, psd_h1), whiten_template(h90_r, fs, pf_h1, psd_h1)
            h0_l1, h90_l1 = whiten_template(h0_r, fs, pf_l1, psd_l1), whiten_template(h90_r, fs, pf_l1, psd_l1)

            for d_w, d_inj_w, h0_w, h90_w in [(d_h1_w, d_h1_inj_w, h0_h1, h90_h1), (d_l1_w, d_l1_inj_w, h0_l1, h90_l1)]:
                norm_sq = float(np.dot(h0_w, h0_w))
                norm = float(np.sqrt(norm_sq))
                env_null = float(np.hypot(np.dot(d_w, h0_w), np.dot(d_w, h90_w)))
                env_inj = float(np.hypot(np.dot(d_inj_w, h0_w), np.dot(d_inj_w, h90_w)))

                den_norm[k_i] += 1.0
                num_null[k_i] += max(0.0, env_null / norm - rice_factor)
                num_inj[k_i] += max(0.0, env_inj / norm - rice_factor)

                arg = 2.0e-21 * env_inj
                rice_logl_inj[k_i] += float(np.log(i0e(arg)) + arg) - 0.5 * (2.0e-21**2) * norm_sq

    occam = len(pairs) * np.log(1.0 + (kappa_grid * 1e-6) * (2.0 * np.pi * f0_hz) ** 2)
    lnb_null_abs = 0.5 * (num_null**2 / np.maximum(den_norm, 1e-30)) - occam
    lnb_inj_abs = 0.5 * (num_inj**2 / np.maximum(den_norm, 1e-30)) - occam

    joint_lnb_null = lnb_null_abs - lnb_null_abs[0]
    joint_lnb_inj = lnb_inj_abs - lnb_inj_abs[0]
    delta_rice_inj = rice_logl_inj - rice_logl_inj[0]

    b_null, b_est = int(np.argmax(joint_lnb_null)), int(np.argmax(delta_rice_inj))
    print(f"  [Panel a] Noise max Delta ln B = {joint_lnb_null[b_null]:.3f} | Signal Delta ln B(kappa_true) = {joint_lnb_inj[idx_true]:.2f}")
    print(f"  [Panel b] Recovered peak kappa_rec = {kappa_grid[b_est]*1e3:.1f}e-3 ms^2 (true = {kappa_true*1e3:.1f}e-3 ms^2)")

    os.makedirs("figures", exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.3), dpi=300)

    ax1.plot(kappa_grid * 1e3, joint_lnb_null, "--", lw=2.0, color="slategray", label="Real LIGO O2 Noise Only (18 segments)")
    ax1.plot(kappa_grid * 1e3, joint_lnb_inj, "-", lw=2.3, color="tab:blue", label="Real O2 Noise + Phased HMNS Injection")
    ax1.axhline(5.0, color="crimson", ls=":", lw=1.6, label="Detection threshold $\\Delta\\ln B = 5.0$")
    ax1.axvline(kappa_true * 1e3, color="tab:green", ls="--", alpha=0.85, label=f"Injected $\\kappa_{{\\mathrm{{true}}}} = {kappa_true*1e3:.1f}\\times 10^{{-3}}\\ \\mathrm{{ms}}^2$")
    ax1.set_xlabel(r"Conformal memory parameter $\kappa$ [$10^{-3}\ \mathrm{ms}^2$]")
    ax1.set_ylabel(r"Amplitude-profiled $\Delta\ln B(\kappa)$")
    ax1.set_title("(a) Phase-Invariant Coherent Detection")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8.0, loc="upper left")

    ax2.plot(kappa_grid * 1e3, np.zeros_like(kappa_grid), "--", lw=1.8, color="slategray", label="Null hypothesis ($A = 0$)")
    ax2.plot(kappa_grid * 1e3, delta_rice_inj, "-", lw=2.3, color="tab:blue", label=r"Bessel-marginalized $\Delta\ln\mathcal{L}(\kappa \mid A_{\mathrm{cal}})$")
    ax2.axhline(5.0, color="crimson", ls=":", lw=1.6, label="Threshold $\\Delta\\ln\\mathcal{L} = 5.0$")
    ax2.axvline(kappa_true * 1e3, color="tab:green", ls="--", alpha=0.85, label=f"Injected $\\kappa_{{\\mathrm{{true}}}} = {kappa_true*1e3:.1f}\\times 10^{{-3}}\\ \\mathrm{{ms}}^2$")
    ax2.axvline(kappa_grid[b_est] * 1e3, color="darkorange", ls="-.", alpha=0.9, label=f"Recovered peak $\\kappa_{{\\mathrm{{rec}}}} = {kappa_grid[b_est]*1e3:.1f}\\times 10^{{-3}}\\ \\mathrm{{ms}}^2$")
    ax2.set_xlabel(r"Conformal memory parameter $\kappa$ [$10^{-3}\ \mathrm{ms}^2$]")
    ax2.set_ylabel(r"Calibrated $\Delta\ln\mathcal{L}(\kappa \mid A_{\mathrm{cal}})$")
    ax2.set_title("(b) Parameter Recovery via EoS-Calibrated Amplitude")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8.0, loc="best")

    plt.tight_layout()
    out_fig = os.path.join("figures", "fig3_gwosc_o2_bayesian_scan.png")
    plt.savefig(out_fig)
    plt.close()
    print(f"[OK] Saved {out_fig}")

if __name__ == "__main__":
    run_real_gwosc_scan()