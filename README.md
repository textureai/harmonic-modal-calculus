# Harmonic Modal Calculus

**[Read the 24-page monograph (PDF)](HMC_Foundations.pdf)** · [LaTeX source](HMC_Foundations.tex) · [Check the examples](HMC_Foundations_checks.py)

How much of a wave do you need to see to predict what it will do next?

Imagine a sensor that reports only the average height of a wave. A flat line at zero and a sine wave centered on zero give the same reading. Now square the height at every point and take the average again. The flat line still gives zero. A sine wave with peak height one gives **one half**. The first reading threw away a distinction that the next calculation needed.

Harmonic Modal Calculus (HMC) starts with the individual waves, called *modes*, that make up a signal. Each mode has a strength and a phase, which tells you where it is in its cycle. HMC describes how these modes change, combine and become visible to a particular measurement.

## Try three classical physics problems

[See the worked examples, graphs and reproducible calculations](physics/README.md). A heat ripple fades away, a plucked string regains its sharp peak, and two masses can move in opposite directions while their average displacement is zero. Each example compares the same physical measurement at different levels of detail.

![One-mode and full solutions for heat, a string and coupled masses](physics/comparison.png)

## What a smooth orbit can hide

[Explore gravity, gravitational radiation, fluid waves and quantum interference](physics/advanced.md). In one eccentric orbit, 14 harmonics reproduced position with less than 1% relative RMS error. Differentiating that approximation twice gave an acceleration error of 87.5%. The report shows why the measurement matters and includes the code, predictions and numerical results.

## What can you use it for?

The framework is especially useful when you know the rule governing a system but can measure or store only part of its state. It brings three questions into the same calculation.

| Question | Example | Where to start |
| --- | --- | --- |
| Which modes must I keep? | A simulation drops high frequencies. Can pairs of discarded waves produce a low frequency the simulation needs? | §4, p. 8 |
| How wrong could my prediction be? | A sensor misses fine detail, but you have a bound on its strength. Find the best estimate of average squared amplitude and its worst possible error. | §5, p. 10 |
| Can I recover what I missed? | Only one of two coupled oscillators is visible. Find when a second reading reveals the other oscillator and when noise makes recovery unreliable. | §6, p. 12 |

The distinctive focus is on **what information the next operation needs**. For example, differentiating a periodic signal keeps each frequency in its own mode. Multiplication can move information between frequencies. The same choice of which modes to keep can be exact for one operation and inadequate for another.

## Who might find it useful?

- **Signal and audio engineers** can explore cancellation, aliasing and how a shifted set of samples can distinguish waves that initially look identical (§9).
- **Simulation and applied mathematics researchers** can test whether a smaller model can evolve on its own, estimate truncation errors and track exchange with omitted modes (§§4–8).
- **Control and sensing researchers** can compare what one snapshot reveals with what a time record can recover (§6).
- **Students and instructors** can follow the connection between waves, derivatives and integration (§§1–3), then try five exercises with solutions (§11).

## How to read the paper

For a concrete entry point, turn to **page 18**. A wave that completes two cycles and one that completes seven can agree at all five equally spaced sample points. Page 19 shows how to move the sampling points to tell them apart.

The proofs assume familiarity with calculus, complex numbers and linear algebra. The infinite-dimensional arguments also use Hilbert spaces. The paper builds on Fourier analysis, spectral methods and observability theory. It presents a common framework for these tools and makes no claim that the techniques are exclusive to HMC.

## Reproduce the examples

With Python 3 and NumPy installed, run these checks from the repository root.

```sh
python3 HMC_Foundations_checks.py
```

The script checks 188 sampling configurations, a nonlinear wave calculation, shifted samples, a two-mode reconstruction formula and a bound on average squared amplitude. These are finite checks of selected examples. The mathematical proofs are in the paper.

To rebuild the PDF with a full TeX Live installation, run the following command twice to resolve references.

```sh
pdflatex -halt-on-error HMC_Foundations.tex
```
