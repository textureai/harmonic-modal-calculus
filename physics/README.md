# Three physics problems at different resolutions

[Advanced examples — gravity, radiation, fluid waves and quantum interference](advanced.md)

A temperature sensor, a guitar string and two masses on springs give three different answers to one question. **If we keep only the slowest motion, what do we get wrong?**

In ordinary coordinates we follow temperature at each point or track each mass separately. In harmonic modal calculus (HMC) we follow the strength of each pattern, then add the patterns to recover the same measurement. A mode is one such pattern. Resolution here means which modes we retain. The time axis and the physics stay fixed.

![Full and reduced solutions for a heat ring, plucked string and two masses](comparison.png)

**How to read the graphs.** The solid line follows the full physical-coordinate solution. The dashed line uses one mode. On the string the dotted line includes harmonics through 9. Time and position are in scaled units specific to each experiment. Signed error means the reduced answer minus the full answer.

These are two ways of solving the same classical equations. With complete data and all modes, both give the same predictions. Ordinary Fourier analysis and normal-mode mechanics can also obtain these results. HMC makes the choice of retained information explicit and lets us track the resulting error.

## 1. A hot ring loses its fine ripples

A ring has one broad temperature variation with eight smaller ripples on top. We measure temperature relative to the mean at position zero. At release the reading is 1.4.

**Physical coordinates.** On a ring of circumference $2π$, heat flows according to $u_t=u_{xx}$ with initial profile $f(x)=\cos x+0.4\cos(8x)$. The subscripts denote a time derivative and a second spatial derivative. The heat kernel gives a weighted average of the periodic profile. At our sensor this is

$$
u(0,t)=\frac{1}{\sqrt{π}}\int_{-\infty}^{\infty}e^{-s^2}f(2\sqrt{t}\,s)\,ds.
$$

**HMC.** Twice differentiating a cosine of frequency $n$ multiplies it by $-n^2$. Its amplitude therefore obeys $a_n'=-n^2 a_n$. Only two amplitudes are needed.

$$
u(0,t)=e^{-t}+0.4e^{-64t}.
$$

| Time | Both modes | Broad mode alone | Signed error |
|---:|---:|---:|---:|
| 0 | 1.400000 | 1.000000 | −0.400000 |
| 0.1 | 0.905502 | 0.904837 | −0.000665 |

The fine ripple decays 64 times as fast in its exponential rate. If an error of 0.001 is acceptable, the broad mode alone suffices from $t=\log(400)/64$ onward, about 0.0936. This bound holds everywhere on the ring because the omitted cosine has magnitude at most one.

## 2. A plucked string keeps its sharp corners

Pull the midpoint of an ideal fixed-end string up one unit and let go from rest. The initial shape is a triangle. We watch its midpoint. Wave speed is one, length is $π$, and there is no damping.

**Physical coordinates.** For $u_{tt}=u_{xx}$, extend the initial triangle $f(x)=1-|2x/π-1|$ on $[0,π]$ by odd reflection and period $2π$. Two traveling copies solve the problem,

$$
u(x,t)=\tfrac12[f(x-t)+f(x+t)].
$$

The reflection enforces the fixed ends. This is a weak solution at the moving corners, where classical second derivatives need not exist.

**HMC.** Each standing wave has shape $\sin(nx)$ and its amplitude solves $a_n''=-n^2a_n$. Integrating the two straight sides against the sine gives $a_n(0)=8\sin(nπ/2)/(π n)^2$. At the midpoint, the two sine factors multiply to one for odd modes and zero for even modes. Keeping frequencies through $N$ gives

$$
u_N(π/2,t)=\frac{8}{π^2}\sum_{1\le n\le N,\ n\ \mathrm{odd}}\frac{\cos(nt)}{n^2}.
$$

| Highest frequency | Active modes | Peak at release | Signed error |
|---:|---:|---:|---:|
| 1 | 1 | 0.810569 | −0.189431 |
| 3 | 2 | 0.900633 | −0.099367 |
| 9 | 5 | 0.959605 | −0.040395 |
| 31 | 16 | 0.987339 | −0.012661 |

This table also gives a **sharp worst-case bound**. Each omitted term is bounded by its amplitude. At release all omitted terms reach their positive maximum together at the midpoint, so the sum of those amplitudes is the actual maximum absolute error over space and time. At $t=π$ its sign reverses. Waiting cannot remove the error permanently.

## 3. Two masses can move in opposite directions

Two unit masses are connected to each other by a spring of stiffness 1.5. Each is also attached to a wall by a spring of stiffness one. Start at positions (1, 0) relative to equilibrium, both at rest.

**Physical coordinates.** Newton's law gives two interacting accelerations. The script integrates them directly.

$$
x''=-x+1.5(y-x),\qquad y''=-y+1.5(x-y).
$$

**HMC.** Track the shared displacement $q=(x+y)/2$ and the relative displacement $r=(x-y)/2$. Adding and subtracting the equations gives $q''=-q$ and $r''=-4r$. Each starts at 0.5 with zero velocity. Thus

$$
q=0.5\cos t,\quad r=0.5\cos(2t),\quad x=q+r,\quad y=q-r.
$$

| Time | Full position of mass 1 | Shared mode alone | Signed error |
|---|---:|---:|---:|
| 0 | 1 | 0.5 | −0.5 |
| $π/2$ | −0.5 | 0 | +0.5 |
| $2π/3$ | −0.5 | −0.25 | +0.25 |
| $π$ | 0 | −0.5 | −0.5 |

At $t=π/2$ the shared displacement is zero even though the masses are half a unit apart from equilibrium in opposite directions. At $t=π/3$, the first mass is at zero while the shared mode gives +0.25. Just after that instant, at $t=2π/5$, the full answer is −0.25 and the shared mode gives approximately +0.155.

**The measurement matters.** One mode predicts the center of mass exactly for all time. The very same approximation can put an individual mass on the wrong side of equilibrium. This example uses the two normal modes of a symmetric force matrix, extending the paper's finite-dimensional projection viewpoint beyond circular waves.

## Reproduce the comparisons

From the repository root, with Python 3.10 or newer, run

```sh
python3 -m pip install numpy scipy matplotlib
python3 physics/compare.py
```

The [script](compare.py) regenerates the chart. It checks the heat formula against Gaussian quadrature at 121 times, the string against traveling waves on a grid of 101 positions and 801 times, and the masses against direct numerical integration at 801 times. These checks test the calculations on the stated models. They are simulations, with no experimental measurements.

All three [predictions](predictions.md) passed. The two-mode mass solution differed from the direct numerical integration by less than $10^{-12}$ in the initial run. That numerical discrepancy is separate from the much larger signed errors caused by discarding a mode.

See [HMC Foundations](../HMC_Foundations.pdf), especially §§2, 4–6 and 8, for the operator definitions, observation tests and diffusion estimates.
