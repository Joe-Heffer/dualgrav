# Toy models

The models follow stars moving up and down through a disc, in one dimension. The true acceleration is known, so the error in any estimate can be measured.

## The populations

![Velocity and height distributions of the cold and hot toy populations, showing that hot stars move faster and reach greater heights](../figures/explain_populations.png)

*The two populations before a kick, in the fixed potential, drawn with equal numbers.*

* **Cold:** velocity dispersion 12 km/s
* **Hot:** velocity dispersion 25 km/s

Both start in a steady state with the same dispersion at every height. The dispersions are reference values for simulations. They are not those of the high-α and low-α stars in the [real sample](sample.md).

## The kicks

At t = 0, every star’s vertical velocity changes at once. The default size is 5 km/s.

| Kick | Velocity change | Effect |
|---|---|---|
| Uniform | The same everywhere | The whole disc moves one way |
| Breathing | 5 tanh(z / 500 pc) km/s | The two sides move apart |
| Mixed | Half of each | The two sides are disturbed by different amounts |

<div data-player="kicks" markdown>
![Velocity and height distributions of the cold and hot toy populations](../figures/explain_populations.png)
</div>

*Simulated cold stars (12 km/s) in the fixed potential, after a 5 km/s kick. A uniform kick is a bending disturbance, and moves the disc from side to side. A breathing kick makes it thicker and thinner. [Parameters and commit](../figures/animation.json).*

A passing dwarf galaxy ([Widrow et al. (2014)](https://arxiv.org/abs/1404.4069)) or a spiral arm ([Ghosh et al. (2022)](https://arxiv.org/abs/2009.02343)) could disturb the disc in more complicated ways. The kicks are not fitted to the Milky Way.

## Model 1: fixed potential

The gravity never changes, and the stars do not affect each other. It has two parts:

* a disc with a sech² density profile, a surface density of 53 M⊙/pc² and a scale height of 250 pc
* a halo with a uniform density of 0.0084 M⊙/pc³

For comparison, [Read (2014)](https://arxiv.org/abs/1404.1938) estimates 54.2 ± 4.9 M⊙/pc² for the surface density of stars and gas. [de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477) report dark matter densities of 0.011 to 0.016 M⊙/pc³ from most local studies, and 0.008 to 0.013 M⊙/pc³ from most studies of the whole Galaxy. The halo here is at the low end.

The density of stars f(z, v, t) stays constant along each orbit. To find it at any point, the code traces the orbit back to t = 0, undoes the kick and reads off the starting density. No particles are drawn, so there is no random noise.

## Model 2: self-gravity

The two populations supply the disc’s gravity, with equal surface densities. When the stars move, the mid-plane moves with them. Only the halo is fixed.

1. Particles of equal mass move forwards in their own gravity, and the acceleration is stored at every step
2. Orbits are traced back through the stored acceleration, as in model 1

The particles are placed by a fixed rule and not at random, so the run needs no random seed. An even lattice of points is turned into heights and velocities by inverting the cumulative distributions of the steady state. Every particle has a partner on the other side of the plane, moving the other way.

## Continuing force

A kick acts once. Stars that drift through a series of spiral arms are pulled again and again. The models imitate this with an extra force that repeats, in place of a kick or as well as one:

$$a_\text{spiral}(z, t) = -A \tanh(z / 250\ \text{pc})\,\sin(2\pi t / P + \phi)$$

* **Shape:** the same as the pull of the disc in model 1. It reverses sign across the plane, so it drives breathing and not bending
* **Strength:** $A$ is 10% of that disc’s pull far from the plane. This gives 0.135 km/s/Myr at 400 pc
* **Period $P$:** 100, 150, 200, 300 and 600 Myr
* **Phase $\phi$:** 0°, where the force starts from zero, and 90°, where it starts suddenly at full strength
* **Start:** both populations are in a steady state at t = 0, with no kick. They feel the same force

In model 2, the disc’s own gravity responds to the force. Gravity now depends on time in both models, so each output time needs its own backwards run.

An optional ramp makes the force grow smoothly from zero. It was added after the comparison below had failed without it.

The error is measured against two versions of the truth:

* **Total:** all the gravity at that moment, including the spiral’s part
* **Smooth:** the total without the spiral’s part. A steady-state model may be meant to find this one. In model 2 it still includes the disc’s response to the spiral

The model leaves out the horizontal pull of the arms, and its size and shape are not fitted to the Milky Way.

### Comparison with the early table

The [early check](../results/early-checks.md#continuing-disturbance-check) used a force like this, but its script is lost. These choices were written down before the first comparison run. Only the known-answer tests in `tests/test_forcing.py` had been run.

* **Assumed, because the page does not say:** the $\tanh$ shape, $\phi$ = 0°, the least-squares estimator, and the window from 300 to 600 Myr. That window holds a whole number of cycles of 100, 150 and 300 Myr
* **A match** is an RMS value within 0.002 km/s/Myr, or a correlation within 0.02. A difference given as “under 0.001” is entered as 0.001
* **The RMS tolerance is weak at a period of 300 Myr,** where the errors themselves are only 0.003 to 0.007
* **If figures do not match,** other windows, phases and estimators may be tried to find the cause. These are labelled as tried afterwards, and do not count as a match
* **Numerical check:** every setting is made twice as fine together. The change must stay below the [limit](convergence.md#the-limit) of 0.002 km/s/Myr, by the method used there

## Realistic breathing

The [early check](../results/early-checks.md#realistic-breathing-strengths-and-dispersions) gave the population difference for a weaker kick and closer pairs of populations, with self-gravity. Its script is lost. These choices were written down before the first comparison run.

* **Kick:** breathing, 2 km/s, with the same shape as the 5 km/s kick
* **Gravity, main case:** the disc of model 2, with 12 and 25 km/s stars. The other populations are tracers, which move with the disc and add no gravity. The early page does not say this. It is assumed because the page describes one model with more dispersions
* **Gravity, second case:** each pair supplies the gravity, with 26.5 M⊙/pc² each. The 12 and 25 km/s pair is then the same as in the main case
* **Estimator:** least squares, as in the other early checks. Both Jeans forms are reported beside it
* **Share:** the RMS cold–hot difference, divided by the RMS true acceleration in the same time window
* **Breathing gradient:** the RMS over time of $u/z$, where $u$ is the mean vertical velocity. It is found at 400 and 800 pc for 12 and 25 km/s stars, 100 to 300 Myr after the kick. The smallest and largest are compared with the early range of 0.5 to 2.0 km/s/kpc
* **A match** for a share is a difference below 0.002 km/s/Myr as a share of the true acceleration, plus 0.05 percentage points for rounding. For a gradient it is 0.05 km/s/kpc
* **If figures do not match,** the second case and the other estimators may explain why. They do not count as a match
* **Numerical settings:** those [proposed for 300 to 600 Myr](convergence.md#proposed-settings-for-300-to-600-myr), with a velocity step of 0.2 pc/Myr. A run with no kick gives the numerical error at both heights up to 600 Myr

## Reproducing Banik et al.

[Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) found that three populations can agree better with each other than with the truth. This repeats their simulation, described in the [summary of the paper](../literature/banik-widrow-dodelson-2017.md). These choices were written down before the first run.

### What is the same as in the paper

* **Gravity:** a fixed halo, and a disc that moves in its own gravity
* **Start:** disc and tracers get the perturbation $f_1 = \epsilon\,(df_0/d\ln E)\cos(2\theta-\gamma)$, with $\epsilon$ = 0.2 and $\gamma = \pi/2$
* **Tracers:** eight isothermal populations of 20 to 55 km/s that add no gravity
* **Estimate:** each tracer is fitted alone, by the likelihood of a steady isothermal population in their form of potential, with four free parameters

### What differs

* **Particles are placed evenly,** and weights carry the perturbation. The paper drew random stars, so its points have sampling errors of about 1%
* **The fit finds the peak of the likelihood.** The paper sampled it with `emcee`
* **Negative density is set to zero.** For an isothermal tracer, $f_0 + f_1$ is negative at some phases above $E = \sigma^2/\epsilon$. The paper does not say what it did
* **All heights are used in the fit.** The paper does not give a range

### Rules for the comparison

* **Reference values** are read from the vector figures in the arXiv source, not by eye. They are Figure 11 ($K_{1.1}$ for eight populations at 50, 100, 150 and 200 Myr), Figure 9 (three fits at 150 Myr) and Figure 3 (spread in height and velocity)
* **A match in Figure 11 or 9** is a difference of at most three of the error bars drawn there. Figure 9 is compared at 200, 500, 1,100 and 2,000 pc
* **A match in Figure 3** is a difference of at most 0.015 in the fractional change of $\langle z^2\rangle$ or $\langle v^2\rangle$, every 25 Myr up to 200 Myr. Sampling noise with 100,000 stars is about 0.005
* **The main claim** is that at 150 Myr and 1.1 kpc, the 20, 35 and 50 km/s populations are all about 10% high and spread by about 5%. It is reproduced if all three errors are from 5 to 15%, and the spread from largest to smallest is less than half the mean error
* **Numerical check:** halving the time step and table spacing, and doubling the particles, must change every $K_{1.1}/2\pi G$ by less than 0.1 M⊙/pc². The error bars in Figure 11 are 0.5 to 0.8

**A second run with a fitted strength.** The swings in Figure 3 are only 5 to 9%. In a uniform halo, $\epsilon$ = 0.2 would give 20%. This was noticed before the first run. So the comparison is repeated with one number, $\epsilon$, fitted to Figure 3 up to 100 Myr. Figures 9 and 11 then test it. This run is reported separately, and does not replace the first.

**Changed after the first results.** The first run failed the numerical check, with a change of 0.2 M⊙/pc². The script now lists the change for each population and time, and makes the same check on the run with a fitted strength. The limit and every other choice are as they were.

## Mock star samples

A survey gives a finite list of stars. The mocks imitate this by drawing stars at random from model 1, kicking them and moving them along their orbits. They have sampling noise, but no measurement errors or selection effects. They test the code that will be used on real stars.

## Which to trust

Model 2 is closer to a real disc. Self-gravity matters in 3D simulations too: [Asano and Antoja (2026)](https://arxiv.org/abs/2510.11801) found that it delays the winding of the phase spiral. Model 1 is faster and simpler, but it exaggerates how much the populations disagree after a uniform kick. See the [limitations](../results/limitations.md).

The functions are in the [code reference](../code/reference.md), and [getting started](../code/getting-started.md) has the commands.
