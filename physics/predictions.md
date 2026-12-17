# Predictions recorded before the first run

The starting results are the heat multiplier in §8, mode truncation in §2 and the observation test in §§4–6 of HMC Foundations. All examples use dimensionless variables and exact time evolution. Signed error means retained prediction minus full solution.

1. **Heat ring.** Start with cos(x) + 0.4 cos(8x), diffusivity one. At x = 0 a cutoff of one should miss −0.4 exp(−64t). At t = 0.1 its magnitude should be below 0.001. A model where both modes decay at the same rate predicts a miss above 0.3. Check with a real-space Gaussian average.
2. **Plucked string.** For a unit triangular pluck at the midpoint of a string of length π and speed one, the retained peak at release should be low by 1 − (8/π²) Σ 1/n², summing over retained positive odd indices. At cutoffs 1, 3, 9 and 31 the absolute error should strictly decrease. Over a full period the maximum absolute displacement error should equal the release error, with no decay like diffusion. Check against traveling copies of the initial shape.
3. **Coupled masses.** Unit masses and unit wall springs, coupling 3/2. From rest at positions (1,0), the equal-motion and opposite-motion components should oscillate at 1 and 2. Keeping only the first should miss −1/2 on mass one at release and +1/2 at t = π/2. At π it should miss −1/2 on mass one and +1/2 on mass two. Compare to direct integration of the two force equations.

Use absolute tolerances of 1e−11 for the Gaussian integral and string maximum and 1e−9 for numerical integration of the masses. Approximation errors at finite cutoffs are separate from these verification tolerances.
