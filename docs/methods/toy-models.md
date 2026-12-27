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

1. Weighted particles move forwards in their own gravity, and the acceleration is stored at every step
2. Orbits are traced back through the stored acceleration, as in model 1

The particles are placed evenly and not at random, so the run needs no random seed.

## Mock star samples

A survey gives a finite list of stars. The mocks imitate this by drawing stars at random from model 1, kicking them and moving them along their orbits. They have sampling noise, but no measurement errors or selection effects. They test the code that will be used on real stars.

## Which to trust

Model 2 is closer to a real disc. Self-gravity matters in 3D simulations too: [Asano and Antoja (2026)](https://arxiv.org/abs/2510.11801) found that it delays the winding of the phase spiral. Model 1 is faster and simpler, but it exaggerates how much the populations disagree after a uniform kick. See the [limitations](../results/limitations.md).

The functions are in the [code reference](../code/reference.md), and [getting started](../code/getting-started.md) has the commands.
