"""Resolution experiments. Run with python3 advanced.py (NumPy, SciPy, Matplotlib)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy import sin, cos, pi
from scipy.integrate import solve_ivp
from scipy.special import jv

here = Path(__file__).resolve().parent


def harmonic_energy(x, k):
    # Positive/negative frequency pairs, with DC counted once.
    f = np.fft.rfft(x, axis=0, norm="forward")[:k+1]
    power = 2*np.sum(abs(f.reshape(k+1, -1))**2, axis=1)
    power[0] /= 2
    return power


def cutoff(p, fraction):
    return int(np.searchsorted(np.cumsum(p), fraction*p.sum()))


def orbit(e, samples):
    t = np.arange(samples)*2*pi/samples
    # Monotone inversion, valid even close to pericenter.
    lo, hi = np.zeros_like(t), np.full_like(t, 2*pi)
    for _ in range(55):
        E = (lo+hi)/2
        left = E-e*sin(E) < t
        lo, hi = np.where(left, E, lo), np.where(left, hi, E)
    r = np.column_stack([cos(E)-e, np.sqrt(1-e**2)*sin(E), np.zeros_like(E)])
    acc = -r/np.linalg.norm(r, axis=1)[:, None]**3
    k = 1024  # suppress high-frequency roundoff before taking three derivatives
    n = np.arange(k+1, dtype=float)
    pos = harmonic_energy(r, k)
    force = pos*n**4
    direct = harmonic_energy(acc, k)
    assert np.sum(abs(force-direct))/direct.sum() < 1e-9
    Q = r[:, :, None]*r[:, None, :] - np.eye(3)*np.sum(r*r, axis=1)[:, None, None]/3
    power = harmonic_energy(Q, k)*n**6/32
    reference = (1+73*e**2/24+37*e**4/96)/(1-e**2)**3.5
    residual = power.sum()/reference-1
    assert abs(residual) < 1e-6
    def newton(_, y):
        return np.r_[y[2:], -y[:2]/np.linalg.norm(y[:2])**3]
    sol = solve_ivp(newton, (0, 2*pi), [1-e, 0, 0, np.sqrt((1+e)/(1-e))],
                    method="DOP853", t_eval=t[::16], atol=1e-14, rtol=1e-12)
    discrepancy = np.max(abs(sol.y[:2].T-r[::16, :2]))
    assert sol.success and discrepancy < 1e-8
    limits = cutoff(pos, .9999), cutoff(force, .9999), cutoff(power, .99)
    print(f"e={e:.1f} samples={samples} cutoffs={limits} peak={power.argmax()} "
          f"P/Pcirc={power.sum():.9f} through10={power[:11].sum()/power.sum():.9%} "
          f"power relative residual={residual:+.2e} Newton max={discrepancy:.2e}")
    if e == 0:
        assert abs(power[2]-1) < 1e-12 and power[3:].sum() < 1e-12
    if e == .9:
        a = limits[0]
        print(f"At N={a}: position RMS={np.sqrt(pos[a+1:].sum()/pos.sum()):.6%}, "
              f"acceleration RMS={np.sqrt(force[a+1:].sum()/force.sum()):.6%}, "
              f"power retained={power[:a+1].sum()/power.sum():.6%}")
        if samples == 16384:
            print("Position, centered RMS cutoff:", cutoff(np.r_[0., pos[1:]], .9999))
            f = np.fft.rfft(r, axis=0, norm="forward")
            for m in (14, 51, 100, 164, 188, 512):
                def derivative(order):
                    mult = (1j*np.arange(m+1))**order
                    return np.fft.irfft(mult[:, None]*f[:m+1], n=samples, axis=0, norm="forward")
                def tensor(x, y):
                    return x[:, :, None]*y[:, None, :] - np.eye(3)*np.sum(x*y, axis=1)[:, None, None]/3
                a0, a1, a2, a3 = map(derivative, range(4))
                q3 = tensor(a3, a0)+3*tensor(a2, a1)+3*tensor(a1, a2)+tensor(a0, a3)
                via_product = np.sum(q3**2)/samples/32/reference
                via_fft = (harmonic_energy(tensor(a0, a0), k)*n**6).sum()/32/reference
                assert abs(via_product-via_fft) < 1e-8
                print(f"N={m} output cutoff={power[:m+1].sum()/reference:.7%} "
                      f"input cutoff={via_product:.7%} signed excess={via_product-1:+.7%}")
    return limits, power, pos, force


def steepening():
    x = np.linspace(-pi, pi, 16384, endpoint=False)
    t = .9
    # The characteristic starting at a arrives at x=a-t sin(a).
    a = x.copy()
    for _ in range(18):
        a -= (a-t*sin(a)-x)/(1-t*cos(a))
    assert abs(a-t*sin(a)-x).max() < 1e-12
    u = -sin(a)
    n = np.arange(1, 1001)
    b = -2*jv(n, n*t)/(n*t)
    numerical = np.fft.rfft(np.roll(u, len(u)//2), norm="forward")
    assert np.max(abs(b+2*numerical[1:1001].imag)) < 1e-12
    slope = -1/(1-t)
    assert abs((n*b).sum()-slope) < 1e-10
    for k in (1, 10, 50, 100, 200):
        v = b[:k] @ sin(n[:k, None]*x)
        rms = np.linalg.norm(v-u)/np.linalg.norm(u)
        s = n[:k] @ b[:k]
        print(f"Burgers {k=} relative RMS={rms:.6%} slope={s:.7f} "
              f"signed error={s-slope:+.7f} relative shortfall={1-s/slope:.6%}")
        if k == 10:
            reduced = v
    return x, u, reduced


def interference():
    x = 2*pi*np.arange(1024)/1024
    for sign in (1, -1):
        for cutoff_n in (1, 40, 41):
            psi = ((cutoff_n >= 40)*np.exp(40j*x)+sign*(cutoff_n >= 41)*np.exp(41j*x))/np.sqrt(2)
            density = abs(psi)**2
            expected = {1: 0, 40: .5, 41: 1+sign*cos(x)}[cutoff_n]
            np.testing.assert_allclose(density, expected, atol=1e-12, rtol=0)
            print(f"Quantum {sign=:+} N={cutoff_n} density cosine amplitude "
                  f"{2*np.mean(density*cos(x)):+.6f}")
    return x


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for e in (0, .5, .8, .9):
        limits, power, pos, force = orbit(e, 8192)
        assert limits == orbit(e, 16384)[0]
    x, u, reduced = steepening()
    angle = interference()
    navy, red, green = "#143450", "#b64220", "#00776a"
    fig, panels = plt.subplots(2, 2, figsize=(12, 8))
    fig.subplots_adjust(top=.82, bottom=.09, left=.08, right=.97, wspace=.25, hspace=.54)
    fig.text(.06, .932, "What a smooth orbit can hide", fontsize=25, weight="bold", color=navy)
    fig.text(.06, .888, "Top row: one eccentric orbit (e = 0.9). Bottom row: a steepening wave and a quantum ring.",
             fontsize=13, color=navy)
    ax, gw, wave, ring = panels.flat
    for panel, title in zip(panels.flat, ["Gravity   /   Relative RMS error", "Radiation   /   Power per harmonic",
                                         "Fluid wave   /   Near the forming shock", "Quantum ring   /   Density after interference"]):
        panel.set_title(title, loc="left", color=navy, weight="bold", pad=10)
        panel.spines[["top", "right"]].set_visible(False)
        panel.grid(axis="y", alpha=.2)
    for p, name, col in [(pos, "Position", green), (force, "Acceleration", red)]:
        tail = np.sqrt(np.cumsum(p[::-1])[::-1][1:]/p.sum())*100
        ax.semilogy(np.arange(1, 211), tail[:210], color=col, label=name, lw=2.5)
        ax.scatter(14, tail[13], color=col)
    ax.axhline(1, color=navy, ls=":")
    ax.set(ylim=(.01, 130), xlim=(0, 210), xlabel="Highest retained harmonic", ylabel="Error (%)")
    ax.legend(frameon=False)
    share = power/power.sum()*100
    gw.plot(share[:211], color=navy, lw=2.5)
    gw.axvspan(0, 14, color=red, alpha=.18)
    gw.text(85, share.max()*.86, "Peak at harmonic 51", color=navy)
    gw.text(85, share.max()*.7, "First 14 carry 0.66%", color=red)
    gw.set(xlim=(0, 210), ylim=(0, share.max()*1.1), xlabel="Harmonic of orbital frequency", ylabel="Power share (%)")
    wave.plot(x, u, color=navy, label="Full wave", lw=2.5)
    wave.plot(x, reduced, color=red, ls="--", label="10 modes", lw=2.5)
    wave.set(xlim=(-.25, .25), ylim=(-1, 1), xlabel="Position at time 0.9", ylabel="Velocity")
    ring.plot(angle/(2*pi), 1+cos(angle), color=green, label="Aligned at zero", lw=2.5)
    ring.plot(angle/(2*pi), 1-cos(angle), color=red, ls="--", label="Phase reversed", lw=2.5)
    ring.set(xlim=(0, 1), ylim=(0, 2.7), xlabel="Position around ring (turns)", ylabel="Density / mean")
    for panel in (wave, ring):
        panel.legend(frameon=False, ncol=2, loc="upper center", fontsize=9)
    fig.savefig(here/"advanced.png", dpi=160)
