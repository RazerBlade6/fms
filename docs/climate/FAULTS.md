# What is wrong with Earth in the model

The working list of M2.16: every known fault of the model's Earth, ranked by what the maps
need (surface temperature, rain, seasons, ice, winds). One turn of the work takes the
highest fault with a traceable cause, changes one mechanism, tests it alone, and, if it is
adopted, reruns the chain (`scripts/earth_chain.py`). Details and numbers behind each row
are in [OBSERVATIONS.md](OBSERVATIONS.md) under the entry cited; the scorecard is
[EARTH.md](EARTH.md).

State: the working set (`reference/earth/anchored.params`, six layers) as of 2026-11-23,
before the surface-air change. Figures are three members at 2,562 cells with the sea
prescribed unless marked 10,242 (one year) or coupled (year 9 at 10,242 cells). The chain
running on the evening of 2026-11-23 changes rows 2, 6, 9 and 12.

## Open, by rank

| #   | Fault                                   | Model                                  | Observed          | Cause or suspect                                                     | State                            | Entry      |
| --- | --------------------------------------- | -------------------------------------- | ----------------- | -------------------------------------------------------------------- | -------------------------------- | ---------- |
| 1   | Southern Ocean too warm, no ice there   | 283.3 K; ice 0.2 M km² (coupled)       | 274.9 K; 8.9      | The ocean's transports; makes the coupled globe 1.2 K too warm       | Not started                      | O-47       |
| 2   | Too much rain, most of all at 20° to 30° | 3.43 mm/day; 3.0 at 20° to 30°         | 2.69; 1.91        | Evaporation takes the surface's heat (row 6); the Hadley cells (row 3) | Row 6 under way                  | O-24, O-22 |
| 3   | Hadley cells weak and narrow            | 53 and 50; 31 and 35 coupled; edge 27° | 80 and 72; 32–34° | Not investigated                                                     | Not started                      | O-50       |
| 4   | Northern jet too far north, southern too fast | 52°; 39 m/s                       | 37°; 28 m/s       | Not investigated; the top layer's shape (row 10) may add             | Not started                      | O-42       |
| 5   | Arctic ice melts out in summer          | none at its least; 14.9 at most (coupled) | 4.3; 13.3      | Not investigated                                                     | Not started                      | O-36, O-38 |
| 6   | Surface gives too little sensible heat  | 8.1 W/m²; latent 98                    | 20.7; 82          | Whole bottom layer taken as well mixed, so it is 2.3 K too cold      | Fix adopted, chain running       | O-61       |
| 7   | Land temperature pattern                | map RMSE 4.3 K (coupled); 3.3 (10,242) | 0                 | Not investigated                                                     | Not started                      | O-42       |
| 8   | Layer 3 too dry, layers 2 to 4 too warm | 0.92 of NCEP's; +0.5 to +1.7 K         | 1; 0              | Not found; three condensation thresholds cannot do more              | Open                             | O-68       |
| 9   | Clear-sky downward longwave too low     | 303.7 W/m²                             | 311.0             | The cold bottom layer (row 6)                                        | Follows row 6                    | O-66       |
| 10  | Top layer's shape                       | tropics +5 K, polar caps −13 K         | 0                 | One layer above σ 0.25 without the stratosphere's circulation        | Limit, accepted                  | O-60       |
| 11  | Feedback to warming too strong          | 2.37 W/m² per K; 2.25 K per CO₂ doubling | 1.7             | High cloud thins and low cloud grows with warming                    | Limit, accepted 2026-11-23       | O-25       |
| 12  | Clouds send too much longwave down      | 39.5 W/m² added by cloud at the surface | 27 to 30          | Two sheets aimed at the total cover: the low one (0.60) stands for low and middle cloud | Closures refit under way         | O-25       |
| 13  | Hot columns lose too much heat          | 350 W/m² at 330 K                      | flat near 280–300 (theory, unchecked) | The single top layer warms with the surface; matters for hot worlds  | Watching                         | O-65       |

## On target, to be kept

Checked after every adopted change, on both grids: net at the top (+0.40 W/m²; −0.14 at
10,242), clear-sky outgoing longwave (266.6; 265.7), absorbed sunlight (241.5; 240.7),
cloud effects (25.5 and −45.9) and cover (0.671), the top layer's temperature (215.11 K),
land temperature (282.46 K), precipitable water (23.95 kg/m²), the forcing of doubled CO₂
(3.82 ± 0.08 W/m²). Coupled: tropical ocean (300.10 K against 300.19), Arctic Ocean in
the annual mean (262.83 against 261.95), land (282.36 against 282.41).

## Exit rule

Not agreed yet: which rows must be within which tolerance, and which stay as limits, for
M2.16 to close.
