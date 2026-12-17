"""Compare modal cutoffs to physical-coordinate solutions. Run with Python 3.10+."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
pi = np.pi


def heat(t, cutoff):
    # Observation at x=0. Both cosines take value one there.
    return sum(a * np.exp(-n*n*t) for n, a in [(1, 1), (8, .4)] if n <= cutoff)


def gaussian(t):
    # Heat kernel on the line applied to the periodic extension, x = 2 sqrt(t) s.
    def integrand(s):
        x = 2*np.sqrt(t)*s
        return np.exp(-s*s)*(np.cos(x)+.4*np.cos(8*x))/np.sqrt(pi)
    return quad(integrand, -10, 10, epsabs=1e-13, epsrel=1e-13)[0]


def triangle(x):
    # Odd, 2π-periodic extension of the fixed-end pluck.
    z = (x+pi) % (2*pi) - pi
    return np.sign(z)*(1-abs(2*abs(z)/pi-1))


def traveling(x, t):
    return (triangle(x-t)+triangle(x+t))/2


def string(x, t, cutoff):
    return sum(8*np.sin(n*pi/2)*np.sin(n*x)*np.cos(n*t)/(pi*n)**2
               for n in range(1, cutoff+1, 2))


def forces(t, state):
    x, y, u, v = state
    return [u, v, -x+1.5*(y-x), -y+1.5*(x-y)]


def masses(t, both=True):
    common = .5*np.cos(t)
    opposite = .5*np.cos(2*t) if both else 0
    return np.array([common+opposite, common-opposite])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so checks stay enabled")
    th = np.linspace(0, .12, 121)
    h = np.array([gaussian(t) for t in th])
    np.testing.assert_allclose(heat(th, 8), h, atol=1e-11, rtol=0)
    np.testing.assert_allclose(heat(th, 1)-h, -.4*np.exp(-64*th), atol=1e-11, rtol=0)
    assert abs(heat(.1, 1)-h[100]) < .001
    print("Heat, signed error at 0 and 0.1:", (heat(th, 1)-h)[[0, 100]])

    t = np.linspace(0, 2*pi, 801)
    x = np.linspace(0, pi, 101)[:, None]
    field = traveling(x, t)
    previous = np.inf
    for n in [1, 3, 9, 31]:
        err = string(x, t, n)-field
        bound = 1-8/pi**2*sum(1/k**2 for k in range(1, n+1, 2))
        assert 0 < bound < previous
        previous = bound
        np.testing.assert_allclose([err[50, 0], err[50, 400], abs(err).max()],
                                   [-bound, bound, bound], atol=1e-11, rtol=0)
        print(f"String N={n:2}, retained peak {1-bound:.8f}, error {-bound:+.8f}")

    sol = solve_ivp(forces, (0, 2*pi), [1, 0, 0, 0], t_eval=t,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    assert sol.success
    ref = sol.y[:2]
    np.testing.assert_allclose(masses(t), ref, atol=1e-9, rtol=0)
    diff = masses(t, False)-ref
    np.testing.assert_allclose(diff[:, [0, 200, 400]],
                               [[-.5, .5, -.5], [.5, -.5, .5]], atol=1e-9, rtol=0)
    print("Masses, maximum two-mode discrepancy:", abs(masses(t)-ref).max())

    navy, orange, teal = "#153650", "#bc471d", "#00756a"
    fig, axes = plt.subplots(3, 1, figsize=(10, 10))
    fig.subplots_adjust(left=.12, right=.96, top=.88, bottom=.07, hspace=.74)
    fig.text(.06, .955, "What changes when we keep fewer modes?", size=21,
             color=navy, weight="bold")
    fig.text(.06, .92, "Each panel tracks one measurement over time. The dashed curve keeps only the slowest mode.",
             color=navy, size=11)
    for i, (ax, times, exact, low, title, unit) in enumerate([
        (axes[0], th, h, heat(th, 1), "Heat ring   /   The fine ripple fades quickly", "Temperature offset"),
        (axes[1], t, field[50], string(pi/2, t, 1), "Plucked string   /   The sharp peak returns", "Midpoint height"),
        (axes[2], t, ref[0], masses(t, False)[0], "Coupled masses   /   The missing motion changes the sign", "Mass 1 position")
    ]):
        ax.plot(times, exact, color=navy, lw=2.8, label="Full solution")
        ax.plot(times, low, color=orange, lw=2.3, ls="--", label="One mode")
        if i == 1:
            ax.plot(t, string(pi/2, t, 9), color=teal, lw=1.7, ls=":", label="Through mode 9")
        if i:
            ax.set_xticks(np.arange(5)*pi/2, ["0", "π/2", "π", "3π/2", "2π"])
            ax.axhline(0, color="#95acb7", lw=.8, zorder=0)
        ax.set_xlim(0, times[-1])
        ax.set_title(title, loc="left", color=navy, weight="bold", pad=12)
        ax.set_ylabel(unit, color=navy)
        ax.set_xlabel("Time", color=navy, loc="right")
        ax.grid(axis="y", alpha=.18)
        ax.spines[["right", "top"]].set_visible(False)
        ax.legend(frameon=False, fontsize=9, loc="lower left",
                  ncol=3, bbox_to_anchor=(0, -.39))
    fig.savefig(HERE/"comparison.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
