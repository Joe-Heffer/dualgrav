# Pulsar detectability of shared errors

**Current pulsar samples can detect a shared symmetric acceleration error at 3σ only above roughly 35% to 38%, including model-choice systematics.** Shared errors of 5% to 10%, the scale of interest in [Stage 1](../study/stages.md), lie well below that limit.

When two stellar populations share the same disequilibrium error, comparing them misses it. Pulsar timing offers an independent test because it measures line-of-sight accelerations from pulse and orbital period derivatives, without assuming a steady state.

This page estimates the smallest shared error that current and future pulsar timing samples can detect. The calculations live in `src/dualgrav/pulsars.py` and run from `scripts/pulsar_detectability.py`.

## Unit identity

Pulsar papers quote accelerations in mm/s/yr, while this project reports them in km/s/Myr. These two units are identical:

$$
1\text{ mm/s/yr} = \frac{10^{-6}\text{ km/s}}{10^{-6}\text{ Myr}} = 1\text{ km/s/Myr}.
$$

## Published constraints used

The module encodes published local gravity constraints from three papers:

* Donlon et al. (2024), [arXiv:2401.15808](https://arxiv.org/abs/2401.15808): 26 binary pulsars (Table 1) and 24 within 3 kpc used for local potential fits (Table 2).
* Donlon et al. (2025), [arXiv:2501.03409](https://arxiv.org/abs/2501.03409): 53 binary and spin pulsars (48 within 3 kpc), quoting $\rho_0 = 0.108 \pm 0.008\text{ (stat)} \pm 0.011\text{ (sys)}\ M_\odot/\text{pc}^3$ and a Lorentzian intrinsic scatter $\xi = 1.6$ mm/s/yr across all three Table I potential models ($\Delta\text{AIC} \le 2.2$).
* Donlon, Widrow and Chakrabarti (2026), [arXiv:2511.15865](https://arxiv.org/abs/2511.15865): non-parametric divergence-theorem mock accuracy of roughly 10% on $\bar{\rho}(750\text{ pc})$ with 50 pulsars and 1% with 1,000 sources, plus a dark matter power-law fit $\rho_\odot = 0.006 \pm 0.012\ M_\odot/\text{pc}^3$ within 1 kpc.

For the $\log_{10}(\alpha)$ parameters in Table 2 of Donlon et al. (2024), the fractional 1σ uncertainty is approximated as $\sigma_\alpha / \alpha = \ln(10)\,\sigma_{\log_{10}\alpha}$.

## Minimum detectable shared error

For a combined uncertainty $\sigma = \sqrt{\sigma_\text{pulsar}^2 + \sigma_\text{Jeans}^2}$, the minimum detectable fractional shared error is $3\sigma$ for a 3σ detection threshold, or $(z_{0.975} + z_{0.80})\sigma \approx 2.80\,\sigma$ for 80% power at a two-sided false-positive rate of 5%.

The table below sets $\sigma_\text{Jeans} = 0\%$ (an optimistic limit that isolates the pulsar precision).

| Constraint | $N$ | Stat 1σ | Total 1σ | 3σ (stat only) | 3σ (total) | 80% power (total) |
|---|---|---|---|---|---|---|
| D24 $\alpha$ model | 24 | 13.8% | 13.8% | 41.4% | 41.4% | 38.7% |
| D24 $\alpha$–$\beta$ model | 24 | 29.9% | 29.9% | 89.8% | 89.8% | 83.9% |
| D24 anharmonic model | 24 | 18.4% | 18.4% | 55.3% | 55.3% | 51.6% |
| D24 Oort limit $\rho_0$ | 24 | 27.4% | 27.4% | 82.3% | 82.3% | 76.8% |
| D25 headline $\rho_0$ | 48 | 7.4% | 12.6% | 22.2% | 37.8% | 35.3% |
| D25 headline $\rho_{0,\text{DM}}$ | 48 | 25.5% | 25.7% | 76.5% | 77.1% | 72.0% |
| D25 isothermal $\rho_0$ | 48 | 6.7% | 6.7% | 20.2% | 20.2% | 18.9% |
| D25 exponential $\rho_0$ | 48 | 6.9% | 6.9% | 20.8% | 20.8% | 19.4% |
| D25 Miyamoto–Nagai $\rho_0$ | 48 | 9.7% | 9.7% | 29.1% | 29.1% | 27.2% |
| D26 divergence theorem (50) | 50 | 10.0% | 10.0% | 30.0% | 30.0% | 28.0% |
| D26 divergence theorem (1,000) | 1,000 | 1.0% | 1.0% | 3.0% | 3.0% | 2.8% |
| D26 DM power law (1 kpc) | 50 | 200.0% | 200.0% | 600.0% | 600.0% | 560.3% |

Adding a 2% or 5% Jeans measurement error raises the D25 headline 3σ threshold slightly, because the 12.6% pulsar error dominates. With a 5% Jeans error, the 3σ threshold for the D26 1,000-pulsar forecast rises from 3.0% to 15.3%.

### Ideal binary-sample bound

The 26 binary pulsars in Donlon et al. (2024) Table 1 span 1σ uncertainties from 0.12 to 18.0 km/s/Myr. Their ideal inverse-variance combined precision is 0.099 km/s/Myr without intrinsic scatter (6.4% of the `DiscHaloPotential` pull of 1.54 km/s/Myr at 400 pc, or 5.4% of 1.83 km/s/Myr at 800 pc). Adding the Donlon et al. (2025) intrinsic scatter of $\xi = 1.6$ km/s/Myr in quadrature raises this floor to 0.466 km/s/Myr (30.4% at 400 pc, 25.5% at 800 pc).

## Vertical asymmetry versus symmetric breathing

Donlon et al. (2025) Eq. (20) fits a north–south acceleration difference $\Delta a_z(z) = 2 f_1 z + 2 f_3 z^3$ with $z$ in kpc, finding $f_1 = -0.5 \pm 0.2$ mm/s/yr/kpc and $f_3 = 0.3 \pm 0.5$ mm/s/yr/kpc³. The one-sided asymmetry relative to the midplane average is half of this, $\delta a_z(z) = f_1 z + f_3 z^3$.

For $\rho_{13} = 0$ (uncorrelated $f_1$ and $f_3$):

* At 400 pc: 1σ is 0.086 km/s/Myr (5.6% of the `DiscHaloPotential` pull; 3σ is 16.8%). The correlation envelope over $|\rho_{13}| \le 1$ spans 0.048 to 0.112 km/s/Myr (3.1% to 7.3% at 1σ).
* At 800 pc: 1σ is 0.302 km/s/Myr (16.5% of the pull; 3σ is 49.5%). The envelope spans 0.096 to 0.392 km/s/Myr (5.2% to 21.4% at 1σ).

This constrains bending-like (odd-force) asymmetries more tightly than the total midplane density. It does not separate a symmetric breathing error from the true disc potential, because both are odd in $z$.

## Requirements for future pulsar samples

Anchoring at the Donlon et al. (2025) statistical precision (7.4% with $N = 48$) and scaling statistical error as $1/\sqrt{N}$:

| Target 3σ error | Systematic 1σ floor | Pulsars needed |
|---|---|---|
| 5% | 0.0% | 948 |
| 5% | 1.0% | 1,481 |
| 5% | 3.0% | Unreachable (floor exceeds 5%/3) |
| 5% | 10.2% (D25 model choice) | Unreachable |
| 10% | 0.0% | 237 |
| 10% | 1.0% | 260 |
| 10% | 3.0% | 1,248 |
| 10% | 10.2% (D25 model choice) | Unreachable |

## Main conclusion

* Current pulsar timing data can detect a shared symmetric acceleration error at 3σ only if it exceeds roughly 35% to 38% including model-choice systematics (about 20% to 22% statistical only, or 41% to 90% in the 2024 binary-only sample).
* Shared errors of 5% to 10%, the scale of interest in [Stage 1](../study/stages.md), are currently below the pulsar detection limit.
* Detecting a 5% shared error at 3σ requires roughly 1,000 or more well-measured pulsars and potential-model systematics below about 1%.

## What this does not show

* These bounds use published summary uncertainties and an inverse-variance benchmark, not a full pulsar-by-pulsar joint likelihood with spatial geometry and period-derivative covariances.
* The $\ln(10)\,\sigma_{\log_{10}\alpha}$ conversion is a first-order approximation for large logarithmic uncertainties (such as the 2024 $\alpha$–$\beta$ model).
* The `d26_divergence_50` and `d26_divergence_1000` rows quote mock accuracies from Donlon, Widrow and Chakrabarti (2026) and not real-data systematic error bars.
* The sample-size scaling assumes new pulsars match the average information content of the Donlon et al. (2025) sample and does not account for Galactic-position selection effects or Shklovskii-correction distance errors.
