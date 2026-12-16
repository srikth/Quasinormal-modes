
import numpy as np
from scipy.optimize import fsolve
from scipy.special import lambertw
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt


# -------------------------------------------------- Leaver continued fraction
def leaver_condition(w, l=2, s=2, depth=500):
    """Continued-fraction residual; its roots are the QNM frequencies (2M = 1)."""
    eps = s * s - 1
    alpha = lambda n: n * n + (2 - 2j * w) * n + 1 - 2j * w
    beta = lambda n: -(2 * n * n + (2 - 8j * w) * n - 8 * w * w - 4j * w + l * (l + 1) - eps)
    gamma = lambda n: n * n - 4j * w * n - 4 * w * w - eps - 1
    f = 0
    for n in range(depth, 0, -1):
        f = alpha(n - 1) * gamma(n) / (beta(n) - f)
    return beta(0) - f


def qnm(guess, l=2, s=2):
    """Refine a QNM frequency (in 1/M units) starting from a complex guess."""
    g = 2 * guess                                   # convert M=1 -> 2M=1 units
    fun = lambda x: [leaver_condition(x[0] + 1j * x[1], l, s).real,
                     leaver_condition(x[0] + 1j * x[1], l, s).imag]
    x = fsolve(fun, [g.real, g.imag], xtol=1e-13)
    return (x[0] + 1j * x[1]) / 2


# ------------------------------------------------------------ time domain ---
def rw_potential(r, l, s=2):
    return (1 - 2 / r) * (l * (l + 1) / r**2 + (1 - s * s) * 2 / r**3)


def evolve_ringdown(l=2, s=2, x_obs=40.0, t_end=300.0):
    dx, dt = 0.1, 0.05
    x = np.arange(-400.0, 900.0, dx)
    r = 2 * (1 + lambertw(np.exp(x / 2 - 1)).real)     # invert r* = r + 2 ln(r/2 - 1)
    V = rw_potential(r, l, s)
    psi = np.exp(-((x - 20.0) ** 2) / (2 * 4.0**2))
    psi_old = psi.copy()                                # momentarily at rest
    i_obs = int(np.argmin(abs(x - x_obs)))
    c2 = (dt / dx) ** 2
    ts, sig = [], []
    for step in range(int(t_end / dt)):
        lap = np.zeros_like(psi)
        lap[1:-1] = psi[2:] - 2 * psi[1:-1] + psi[:-2]
        new = 2 * psi - psi_old + c2 * lap - dt**2 * V * psi
        psi_old, psi = psi, new
        if step % 4 == 0:
            ts.append(step * dt)
            sig.append(psi[i_obs])
    return np.array(ts), np.array(sig)


def fit_ringdown(t, y, t0, t1):
    m = (t >= t0) & (t <= t1)
    model = lambda tt, A, wr, wi, ph: A * np.exp(-wi * (tt - t0)) * np.cos(wr * (tt - t0) + ph)
    p0 = [abs(y[m]).max(), 0.37, 0.089, 0.0]
    popt, _ = curve_fit(model, t[m], y[m], p0=p0, maxfev=20000)
    return popt


# ------------------------------------------------------------------ main ----
def run_checks():
    ref = {(2, 0): 0.37367 - 0.08896j, (2, 1): 0.34671 - 0.27391j, (3, 0): 0.59944 - 0.09270j}
    guesses = {(2, 0): 0.37 - 0.09j, (2, 1): 0.35 - 0.27j, (3, 0): 0.60 - 0.09j}
    print("Leaver continued fraction (gravitational, s = 2), M = 1")
    out = {}
    for (l, n), g in guesses.items():
        w = qnm(g, l=l)
        out[(l, n)] = w
        print(f"  l={l}, n={n}: {w.real:.5f} {w.imag:+.5f}i   (published {ref[(l, n)].real:.5f} {ref[(l, n)].imag:+.5f}i)")
    return out


def make_plot(modes):
    t, y = evolve_ringdown()
    # Fit only after the prompt pulse and its reflection have passed (t ~ 90 M
    # for this observer position); earlier data is not yet a clean ringdown.
    t0, width = 90.0, 40.0
    A, wr, wi, ph = fit_ringdown(t, y, t0, t0 + width)
    w_ref = modes[(2, 0)]
    print("Time-domain ringdown fit (l = 2):")
    print(f"  fitted   w = {wr:.4f} - {wi:.4f}i")
    print(f"  Leaver   w = {w_ref.real:.4f} {w_ref.imag:+.4f}i")

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    ax[0].semilogy(t, abs(y) + 1e-14, lw=0.8, label="simulation, |psi|")
    tt = np.linspace(t0, t0 + width, 400)
    ax[0].semilogy(tt, abs(A) * np.exp(-wi * (tt - t0)), "r--", label=f"fit: decay rate {wi:.4f}")
    ax[0].set(xlabel="t / M", ylabel="|psi|", ylim=(1e-8, 1), title="Regge-Wheeler ringdown (l = 2)")
    ax[0].legend()
    ax[0].grid(alpha=0.3)

    for (l, n), w in modes.items():
        ax[1].plot(w.real, w.imag, "o", label=f"l={l}, n={n}")
        ax[1].plot(-w.real, w.imag, "o", color="gray", alpha=0.4)
    ax[1].plot(wr, -wi, "kx", ms=10, label="time-domain fit (l=2)")
    ax[1].set(xlabel=r"Re $\omega$ M", ylabel=r"Im $\omega$ M", title="Schwarzschild QNM frequencies")
    ax[1].legend()
    ax[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("quasinormal_modes.png", dpi=150)
    print("Saved quasinormal_modes.png")


if __name__ == "__main__":
    modes = run_checks()
    make_plot(modes)
