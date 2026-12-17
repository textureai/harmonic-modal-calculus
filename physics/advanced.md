# What a smooth orbit can hide

A reconstructed orbit can look right while its acceleration is badly wrong. In an eccentric binary, the order in which we simplify the orbit and compute radiation can even reverse the sign of the error.

![Four comparisons of modal resolution](advanced.png)

These are dimensionless simulations. HMC supplies a way to track which harmonics a calculation uses. The laws of motion are standard. No observation of a real binary, new gravitational law or physical interpretation of Lunicity is assumed.

## Newtonian gravity and binary radiation

Imagine recording one orbit at equal time intervals. Harmonic 1 repeats once each orbit, harmonic 2 twice, and so on. The closer the eccentricity is to one, the shorter and sharper the closest passage becomes. A long, smooth stretch can dominate the position record while that brief encounter dominates acceleration and radiation.

| Eccentricity | Position within 1% RMS | Acceleration within 1% RMS | 99% of radiation power | Strongest radiation harmonic |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 2 | 2 |
| 0.5 | 5 | 13 | 12 | 4 |
| 0.8 | 10 | 63 | 56 | 18 |
| 0.9 | 14 | 188 | 164 | 51 |

Each entry is a harmonic number. The first three columns of results give the smallest cutoff meeting the stated criterion. Relative RMS is the square root of time-averaged squared vector error divided by the RMS magnitude of the full vector. Power is a separate criterion. Position includes the mean relative to the force center. Removing the mean from the denominator changes 14 to 23 at eccentricity 0.9.

At eccentricity 0.9 and cutoff 14 the position error was **0.966%** and the acceleration error **87.525%**. Here acceleration is obtained by differentiating the retained position twice. Evaluating the inverse-square law on the approximate position would be a different procedure. Each time derivative multiplies harmonic n by its angular frequency in magnitude. The squared acceleration error therefore weights position errors by n to the fourth power.

### A nonlinear operation changes the answer

For leading gravitational radiation the relevant pattern is the trace-free quadrupole, a combination of products of position coordinates. Compare two procedures on the same orbit.

1. **Filter the output.** Form the quadrupole of the full orbit and retain its harmonics through N.
2. **Filter the input.** Retain position harmonics through N, form the quadrupole and keep all resulting frequencies through 2N.

| N | Output filtered, power / true power | Input filtered, power / true power | Input signed error |
|---:|---:|---:|---:|
| 14 | 0.6581% | 10.2950% | −89.7050% |
| 51 | 36.0028% | 84.2889% | −15.7111% |
| 100 | 85.7075% | 102.6728% | +2.6728% |
| 164 | 99.0363% | 100.3960% | +0.3960% |
| 188 | 99.6873% | 100.1432% | +0.1432% |
| 512 | ≈100% | ≈100% | see numerical log |

Filtering the output drops nonnegative contributions to power. Filtering the input changes which terms add or cancel inside each quadrupole harmonic before squaring. The resulting power can overshoot. The two procedures use different output bandwidths. This is an order-of-operations test, not a comparison at equal computational cost. A truncated orbit is an approximation to the trajectory and need not obey Newton's equation exactly.

### How the calculation was checked

Set semimajor axis and gravitational parameter to one. Solve Kepler's equation E − e sin E = t by bisection. The relative position is (cos E − e, √(1−e²) sin E, 0). Direct integration of Newton's inverse-square equation agreed within 1.7 × 10⁻¹⁰ in every sampled coordinate. The acceleration spectrum was checked directly from the force law on the full orbit.

Use Q = rrᵀ − I |r|²/3 per unit reduced mass. The power relative to a circular binary of the same masses and semimajor axis is the orbital mean of the sum of squared third time derivatives of all Q entries divided by 32. The circular normalization follows by substituting r = (cos t, sin t, 0). This leading weak-field, slow-motion model ignores inspiral and relativistic corrections. The units leave the physical velocity scale free.

The independently known [Peters–Mathews enhancement formula, reproduced on p. 7](https://arxiv.org/pdf/1501.02314#page=7) gives (1 + 73e²/24 + 37e⁴/96)/(1−e²)^(7/2). At e = 0.9 both methods give about 1243.11348 times circular power. The relative residual was below 3 × 10⁻¹³ across all cases. Doubling the grid from 8192 to 16384 samples left the thresholds unchanged. The spectrum was capped at 1024 to limit differentiated roundoff. For the input-filtered case a separate product-rule calculation reproduced the power ratios to within 10⁻⁸.

## A fluid wave shortly before a shock

In the inviscid Burgers model, each piece of the wave travels at its own velocity. Starting with u = −sin x, the piece starting at a moves to x = a − t sin a. Differentiating this map gives central slope −1/(1−t). At time 0.9 the exact slope is −10. At time 1 the smooth description breaks down.

| Cutoff | Relative RMS velocity error | Central slope | Signed slope error |
|---:|---:|---:|---:|
| 10 | 4.8965% | −4.71165 | +5.28835 |
| 50 | 0.2219% | −9.00842 | +0.99158 |
| 100 | 0.0189% | −9.83845 | +0.16155 |
| 200 | 0.00032% | −9.99467 | +0.00533 |

Ten modes miss 52.9% of the steepness. The script compares the direct characteristic solution with the sine coefficients −2 Jₙ(nt)/(nt), where Jₙ is a Bessel function. This tests reconstruction at a fixed time, not a time-stepped nonlinear solver.

## Quantum interference on a ring

Combine equal amplitudes of waves making 40 and 41 turns around a ring. In units where the mean probability density is one, squaring the magnitude gives 1 + cos x. Flipping the sign of the second amplitude gives 1 − cos x. Both states have exactly the same separate mode powers. Their preferred positions are half a turn apart.

A sensor retaining the mean and first harmonic of the **density** sees the entire pattern. Applying that cutoff to the **wavefunction** first erases both inputs. Keeping only the mode at 40 gives uniform density 0.5 before renormalization. Renormalization restores the mean but cannot restore the interference. This is a state representation test, not a model of a quantum measurement apparatus.

## Reproduce

With NumPy, SciPy and Matplotlib installed, run `python3 physics/advanced.py` from the repository root. See the [predictions](advanced_predictions.md), [script](advanced.py) and [signed numerical results](advanced_results.txt). The four initial predictions and the recorded input-filtering follow-up passed. The overshoot at 100 was an exploratory finding.
