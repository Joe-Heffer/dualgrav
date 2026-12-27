# Limitations

dualgrav contains two toy models of a disc, both in one dimension. In the first, the gravity is fixed. In the second, the stars supply the disc’s gravity, so the disc moves with them. Neither uses real data. Real stars have been [selected and counted](decisions/0003-first-pass-sample.md), but no gravity has been estimated from them, and nothing here yet supports a claim about the Milky Way’s gravity.

These are the main things to keep in mind when reading the results:

* **The fixed potential exaggerates the difference after a uniform kick.** With self-gravity and the least-squares estimator, both populations have the same error, so their difference disappears. With the Jeans estimator used here, a difference remains, because the disc’s own motion adds to ⟨v²⟩.
* **One published figure is not reproduced.** For the mixed kick, the plan gives a cold–hot difference of 0.074 km/s/Myr. This model gives 0.087 north of the plane and 0.070 south. The cause is unknown.
* **The halo does not respond.** Its density is uniform and it stays still.
* **The models have one dimension.** They leave out coupling between vertical and horizontal motion.
* **They have no selection effects or measurement errors.** Only the mock samples have sampling noise. They use the fixed potential, without self-gravity.
* **The kicks are idealised.** Their size and shape are not fitted to the Milky Way.
* **A small difference between populations does not mean a small error.** They can agree and both be wrong.
