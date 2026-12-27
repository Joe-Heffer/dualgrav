# Uniqueness with several disturbed populations: evaluation of the search

26 December 2026. Evaluates an automated report on when one snapshot of several non-stationary populations fixes the acceleration. Relates to H3 and model 5. The resulting changes are in version 2.12 of the plan.

## Verdict

The report is useful, and its main conclusion holds: a snapshot fixes the acceleration only as far as the assumptions about ∂f_k/∂t allow. Adding populations does not remove this. Two of its derived statements need correcting before use.

No paper was found on the exact case. The search was targeted, and two likely sources were not read (Amirov 2001, Neshchadim 2008), so novelty is provisional.

## Corrections to the report

1. **The general criterion is incomplete.** It tests b·∂f_k/∂v against a separate class G_k for each population. That does not cover constraints linking populations, such as a common disturbance. The correct test uses one joint class G: a is unique if and only if no b ≠ 0 has (b·∂f_1/∂v, …, b·∂f_K/∂v) in G.
2. **“Sharing an integral of motion does not make populations redundant” is misleading here.** It holds only if every population changes at the same relative rate, g_k = f_k h.
    * Take f_k = F_k(Q), with Q the shared distorted quantity. Then g_k/f_k = (F_k′/F_k) ∂Q/∂t, which differs between populations
    * For isothermal populations, the relative rates differ by the ratio of 1/σ²: 4.3 for 12 and 25 km/s
    * Imposing equal rates forces ∂Q/∂t = 0, so it returns the steady-state answer. A numerical check gave the same error as the ordinary pointwise estimate

The plan’s statement that a second population adds no new contour shape in 1D therefore stands.

## Checks

| Claim | Result |
|---|---|
| An et al. (2021), section 5: solvable if ∂f/∂t is known, insoluble without more assumptions if unknown | Confirmed. It treats one population |
| An et al., equation 25: bias from setting ∂f/∂t to zero | Confirmed |
| Green et al. (2023): rank argument, moving frames, metallicity as an extra dimension | Confirmed. The last two are not implemented |
| Nguyen and Malysheva, Proposition 46 | Not confirmed. Only the abstract was available |
| Minimum-norm error formula | Confirmed algebraically and numerically |
| Coherent-kick counterexample | Confirmed algebraically |
| Rotating frame “generically” unique | Not checked. The report gives no proof |
| Other papers in the report | Not checked |

## Consequences for the plan

### Model 5 and H3

* **“One common disturbance” is not a sufficient constraint.** If f_k = F_k(Q), any change b in the acceleration is absorbed by changing ∂Q/∂t by −b ∂Q/∂v, for any number of populations. Confirmed numerically
* **A coherent kick is the basic failure.** For isothermal populations, a = −∇(Φ + ψ) with g_k = −(v·∇ψ/σ_k²) f_k fits the same snapshot as a steady state in Φ. All single-population estimates then agree and are all wrong. This is the uniform-kick result in the self-gravitating disc
* **Learned responses remain possible**, but the answer then depends on the training simulations. Report how it changes with them

### Model 4

In 1D, a squared-loss steady-state fit with a shared acceleration returns a weighted average of the single-population answers. It cannot beat the better one at a point unless their errors have opposite signs.

For Gaussian populations of 12 and 25 km/s with equal local density, the cold population gets most of the weight:

| Loss | Weight of a population | Cold share |
|---|---|---|
| (∂f/∂t)² | n²/σ³ | 90% |
| (∂f/∂t)²/f | n/σ² | 81% |

The cold population usually has the larger disequilibrium error, so model 4 may do worse than the hot population alone. Deep Potential’s loss differs and was not tested.

### H1, H4 and H5

* **H1 is still testable.** Non-uniqueness means that the difference cannot bound the missed error by itself. A statistical relation can still exist in simulations, and depends on the disturbances in them
* **H4 gains a method.** If the size of ∂f_k/∂t is limited, the allowed accelerations form a finite range. The limit must come from outside the snapshot, such as simulations matched to observed breathing
* **H5 and the pulsars matter more**, because they add information that the populations lack. A spiral fit works through its own assumptions, including a static potential

## Plan changes made in version 2.12

1. Replace the “one common disturbance” option for model 5 with a class that passes the joint test above
2. Before Stage 4, test each proposed class: add b·∂f_k/∂v to simulated data and check that the fit does not absorb it
3. Restate H3 as conditional on a stated class of disturbances, and report sensitivity to it
4. Compute model 4’s population weights, and test weights chosen on training runs
5. Report a range of accelerations as well as a best value for H4
6. Add the argument to the Stage 1 paper as a short theory section. It is elementary, so it is unlikely to support a paper alone

The Stage 1 thresholds need no change.

## Still to check

* Amirov (2001) and Neshchadim (2008), before claiming novelty
* Proposition 46 of arXiv:2609.35060
* Made-to-measure modelling and the Tremaine–Weinberg method, which the report did not search

## References

* [arXiv:2106.05981](https://arxiv.org/abs/2106.05981): An et al. (2021)
* [arXiv:2205.02244](https://arxiv.org/abs/2205.02244): Green, Ting and Kamdar (2023)
* [arXiv:2609.35060](https://arxiv.org/abs/2609.35060): Nguyen and Malysheva
* [doi:10.1515/jiip.2008.017](https://doi.org/10.1515/jiip.2008.017): Neshchadim (2008), title only

The papers were read by automated extraction. Check them against the PDFs before quoting.
