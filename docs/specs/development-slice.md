# Development slice

The development slice is a small part of the Gaia data used to build and debug the analysis. It is left out of the final result, so that early looks cannot tune the answer. It was defined before any data were downloaded.

## Definition

The slice is every star with Galactic longitude l from 60° to 120°, at any latitude or distance. It covers both sides of the plane.

The [first-pass sample](first-pass-sample.md) is the part of the slice that passes the cuts on that page.

## Rules for use

* Only the slice may be used until the analysis choices are fixed. After that, the final result uses the other 300° of longitude
* Leave the whole wedge out of the final result, in both DR3 and DR4
* Two catalogues cannot be filtered by longitude before transfer. The [exception for streaming them](first-pass-sample.md#data-sources) is part of the first-pass sample

## Reasons

* **A wedge, not random stars.** All nearby stars share one gravitational field and one disturbance. A random sample would give a noisier version of the final answer, so early looks could still tune it
* **This direction.** Distance from the Galactic centre changes little along it, and APOGEE covers the northern sky better
* **Longitude alone.** A star’s longitude hardly changes between data releases, but its distance can. The rule therefore needs no matching of stars between DR3 and DR4

## Limits

* The final result loses about a sixth of the longitude range
* The slice reduces early tuning and does not rule it out. Neighbouring regions share some of the same disturbance, and maps of the whole region are already published
* The slice may differ from the rest of the sky in dust and star counts
