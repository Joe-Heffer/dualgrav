# Spiral arms: origin, structure and breathing motions

A short review for [issue #54](https://github.com/Joe-Heffer/dualgrav/issues/54). It checks the origin, number, pattern speed and lifetime of the Milky Way’s spiral arms, the observational limits on their vertical forcing and breathing motions, and what those mean for this project’s disturbance choices.

!!! warning "Read before quoting"

    Most entries below come from arXiv abstracts, published abstracts and review snippets, not full-text readings. Check exact figures, definitions and error bars against the PDFs before quoting them in a paper.

## In brief

There is still no consensus on the origin or pattern speed of the Milky Way’s spiral arms. Studies of young open clusters in Gaia favour dynamic, roughly co-rotating arms that grow and dissolve, while some kinematic maps of field stars report arm–interarm velocity differences that favour arms moving at a different speed from the disc. In the solar neighbourhood, the only dynamical mass measurement of a spiral arm so far finds a relative surface-density over-density of about 20% and a width of about 400 pc for the Local Arm. Tidally induced spirals can also drive coherent vertical breathing motions that look like internal spiral driving.

Our current disturbance choices are a useful baseline, but they leave out non-periodic growth and decay, and our 10% forcing amplitude is at the lower end of a 20% over-density.

## Origin, pattern speed and lifetime

* **Single constant pattern speed vs co-rotating arms.** Using Gaia DR2 open clusters younger than 50 Myr, [Dias et al. (2019)](https://doi.org/10.1093/mnras/stz1196) (MNRAS 486, 5726) fitted a single pattern speed of Ωₚ = 28.2 ± 2.1 km/s/kpc with no difference between the Sagittarius–Carina, Local and Perseus arms, placing corotation near the Sun (8.51 ± 0.64 kpc for R₀ = 8.3 kpc and V₀ = 240 km/s).
* **Open clusters in Gaia EDR3.** [Castro-Ginard et al. (2021)](https://arxiv.org/abs/2105.04590) (`arXiv:2105.04590v1`, A&A 652, A162) traced the Perseus, Local, Sagittarius and Scutum arms with 264 young open clusters added to 84 high-mass star-forming regions. Using clusters younger than 80 Myr, they found that the arms nearly co-rotate with field stars at any given radius, discarding a single common pattern speed.
* **Open clusters in Gaia DR3.** [Liu et al. (2025)](https://arxiv.org/abs/2501.14215) (`arXiv:2501.14215v1`, MNRAS 537, 2403) found no theoretical age gradient across the arms and pattern speeds consistent with the rotation curve. They favour dynamic, transient arms that emerge and dissipate, suggesting the Local Arm is growing while Sagittarius–Carina and Perseus show opposing trends.
* **Field-star kinematics point the other way.** [Martinez-Medina, Pérez-Villegas and Peimbert (2022)](https://arxiv.org/abs/2109.04696) (`arXiv:2109.04696v2`, [doi:10.1093/mnras/stac642](https://doi.org/10.1093/mnras/stac642)) mapped thin-disc velocities in Gaia EDR3 and found at least five clumpy, flocculent kinematic spirals. Two follow Sagittarius–Carina (pitch angle 9.12°, thickness about 400 pc) and Perseus (pitch angle 7.76°, thickness about 600 pc). They argue that arm–interarm velocity differences favour arms that do *not* corotate with the disc.
* **Tidal excitation.** [Kumar et al. (2022)](https://arxiv.org/abs/2208.07096) (`arXiv:2208.07096v1`, [doi:10.1093/mnras/stac2302](https://doi.org/10.1093/mnras/stac2302)) ran 5:1 unbound single fly-by N-body models. The encounters excited strong transient spirals lasting about 2.9 to 4.2 Gyr. The coherent vertical breathing motions stopped when those spirals faded, so the tidal interaction acted indirectly through the spiral arms.
* **Overall picture.** Review work such as [Hunt and Vasiliev (2025)](https://arxiv.org/abs/2501.04075) (`arXiv:2501.04075v2`) notes that classical density-wave arms are a poor match to Gaia DR2 data, leaving transient, recurrent, bar-forced and tidally excited spirals all in play.

## Structure: two, four or multiple arms

* **Fragmented, multi-armed disc.** [Xu et al. (2023)](https://doi.org/10.3847/1538-4357/acc45c) (ApJ 947, 54) argue that the Milky Way is a multiple-arm galaxy with two inner symmetric arms that branch into several irregular outer arms, rather than a grand-design four-arm spiral.
* **Cluster and OB-star maps.** Reviews of Gaia star clusters ([Cantat-Gaudin and Casamiquela 2024](https://arxiv.org/abs/2406.03308), `arXiv:2406.03308v1`) likewise report a fragmented pattern with gaps and high-pitch spurs rather than continuous grand-design arms.
* The exact arm count still depends on the tracer. It matters less for our 1D forcing model than whether stars cross arms periodically or move with them.

## Vertical forcing and breathing motions

* **Dynamical surface-density contrast.** [Widmark and Naik (2024)](https://arxiv.org/abs/2401.04571) (`arXiv:2401.04571v2`, A&A 686, A70) applied the vertical Jeans equation to four absolute-magnitude subsets of Gaia DR3 stars within 3 kpc on a 100 pc grid. They detected an over-density matching the Local Arm in all four samples, inferring a relative surface-density over-density of roughly 20% and a width of roughly 400 pc.
* **Theory of spiral-driven breathing.** [Faure, Siebert and Famaey (2014)](https://arxiv.org/abs/1403.0587) (`arXiv:1403.0587v1`, [doi:10.1093/mnras/stu428](https://doi.org/10.1093/mnras/stu428)) showed with 3D test particles and a linearised Euler model that spiral arms can drive both radial flows and coherent vertical breathing motions without an external satellite. Self-consistent simulations with vertically extended spirals give breathing amplitudes that grow with height ([Debattista 2014](https://doi.org/10.1093/mnrasl/slu069); [Ghosh, Debattista and Khachaturyants 2022](https://arxiv.org/abs/2009.02343), `arXiv:2009.02343v2`).
* **Measured breathing by age.** The breathing gradients measured by Ghosh et al. (2022) and Ding et al. (2021) are recorded in [prior work](../project/prior-work.md#vertical-motion-by-population).
* **Tidal spirals also breathe.** In the fly-by models of [Kumar et al. (2022)](https://arxiv.org/abs/2208.07096), compressing breathing coincides with spiral arm peaks and expanding breathing with inter-arm regions, increasing with height. A breathing signature alone therefore does not cleanly separate internal spirals from satellite-induced spirals.

## Relevance to this project

The points below are this project’s reading, not claims of the papers above.

### Comparison with the continuing disturbance runs

The [continuing force](../methods/toy-models.md#continuing-force) uses a sinusoidal vertical pull with periods of 100, 150, 200, 300 and 600 Myr and an amplitude of 10% of the disc’s pull far from the plane.

* **Period range (100 to 600 Myr).** For a rigid $m$-arm density wave near the Sun ($R_0 \approx 8.2$ kpc, $\Omega_0 \approx 28$ km/s/kpc), the arm-crossing period is $P = 2\pi / (m|\Omega_0 - \Omega_p|)$. If $\Omega_p \approx 20$ km/s/kpc, $P$ is about 190 Myr for $m = 4$ and about 380 Myr for $m = 2$. Near corotation ($\Omega_p \approx 28$ km/s/kpc, as in Dias et al. 2019), $P$ exceeds 600 Myr. The 100 to 600 Myr range therefore covers rigid density waves away from corotation, and is short only if the Sun sits right at corotation.
* **Non-periodic, transient arms.** If the arms nearly co-rotate with the stars and grow or dissipate on a single timescale (Castro-Ginard et al. 2021; Liu et al. 2025), a repeating sine wave misses the right time structure. A single growing-and-fading pulse (a bump in $a_z(z, t)$ lasting of order 100 to 500 Myr) is closer to a transient arm than a periodic wave.
* **Amplitude.** Our toy model’s 10% amplitude matches a ±10% swing around the mean (a 20% peak-to-trough contrast). If the Local Arm’s peak-to-mean over-density is about 20% ([Widmark and Naik 2024](https://arxiv.org/abs/2401.04571)), our 10% amplitude is about half that value. Remember that Widmark and Naik measured the Local Arm dynamically under the steady-state vertical Jeans assumption, so part of their inferred 20% could itself include disequilibrium bias.
* **Smooth vs total truth.** Because a spiral arm has a real local mass over-density, reporting error against both the total and azimuthally averaged acceleration remains essential, as already required in [Stage 1](../study/stages.md#vary-the-disturbance).

### Comparison with the 3D spiral arm run

[Stage 1](../study/stages.md#move-to-3d) already plans a 3D simulation with spiral arms (and a bar if possible), and asks to report underdense, average and overdense regions separately.

* That plan is well aligned with the literature. A 3D run captures what the 1D sinusoidal forcing leaves out: horizontal pulls, co-rotating or transient arms, varying vertical thickness across arms (400 to 600 pc in Martinez-Medina et al. 2022), and the coupling between satellites and tidally induced spirals (Kumar et al. 2022).
* The literature reinforces that our 3D run should not be treated as a single “internal spiral only” control if a satellite is present, because tidally induced spirals drive similar breathing patterns.

## Should our disturbance choices change?

The study design in `docs/study/stages.md` should **not** be edited without agreement. The main recommendation is modest:

* **Keep** the existing 100 to 600 Myr continuing-force runs and the 3D spiral arm run. They still bracket rigid density-wave crossing periods and cover the essential 3D physics.
* **Propose adding (optional, before locking Stage 1).** The stronger force is used only in a [stress test](../methods/stage1-design.md#spiral-forces-close-to-resonance), outside the Stage 1 decision:
  * A **higher-amplitude** continuing-force check (20% of the disc’s pull, alongside the current 10%) to bracket the Widmark and Naik (2024) Local Arm estimate.
  * A **single transient pulse** (grow and decay over ~100 to 300 Myr, rather than repeating indefinitely) to imitate a co-rotating, short-lived arm in 1D.
  * When describing the 3D spiral run, explicitly note whether the arms are self-excited, bar-driven or tidally induced, and keep checking the vertical breathing amplitude and arm–interarm density contrast against observations.

## What this review does not show

* It does not resolve the conflict between open-cluster and field-star pattern speeds.
* It does not establish whether the Milky Way’s Local Arm is a long-lived wave, a transient segment or a tidally induced spur.
* It does not provide a new dynamical constraint on the vertical forcing of the Perseus or Sagittarius–Carina arms, or separate the mass over-density of the Local Arm from Jeans disequilibrium bias.
* It has not yet checked full-text tables and figures of each paper cited above; do that before quoting numbers in a publication.
