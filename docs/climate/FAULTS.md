# What is wrong with Earth in the model

The working list of M2.16: every known fault of the model's Earth, ranked by what the maps
need (surface temperature, rain, seasons, ice, winds). One turn of the work takes the
highest fault with a traceable cause, changes one mechanism, tests it alone, and, if it is
adopted, reruns the chain (`scripts/earth_chain.py`). Details and numbers behind each row
are in [OBSERVATIONS.md](OBSERVATIONS.md) under the entry cited; the scorecard is
[EARTH.md](EARTH.md).

State: the working set (`reference/earth/anchored.params`, six layers) as of 2026-11-23,
after the surface-air change and its refit; the change was kept after the chain's check
(decided 2026-11-23). Figures are three members at 2,562 cells with the sea prescribed
unless marked 10,242 (one year) or coupled (year 9 at 10,242 cells). Next turn, chosen
2026-11-23: row 2.

## Open, by rank

| #  | Fault                                                       | Model                                                                                     | Observed                              | Cause or suspect                                                                                                                                                                                                  | State                                                                 | Entry      |
| -- | ----------------------------------------------------------- | ----------------------------------------------------------------------------------------- | ------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------- | ---------- |
| 1  | Southern Ocean too warm, no ice there                       | 282.3 K; ice 0.6 M km² (coupled)                                                          | 274.9 K; 8.9                          | The ocean's transports. The coupled globe's nearness (288.6 K against 288.3) is this warmth cancelling rows 2 and 7                                                                                               | Not started                                                           | O-47       |
| 2  | Polar winter too cold                                       | Arctic, January to March: −6 to −8 K; −14 to −17 K coupled, with 17.9 M km² of winter ice | 0; 13.3                               | Not traced. The bottom layer north of 50° is 5 to 11 K too cold in winter, the layers above within 2 K                                                                                                            | Found 2026-11-23 (was hidden in the annual mean); next turn: trace it | O-69       |
| 3  | Too much rain, most of all at 20° to 30°                    | 3.32 mm/day; 2.95 at 20° to 30°                                                           | 2.69; 1.91                            | Evaporation still takes too much of the surface's heat (row 8); the Hadley cells (row 4)                                                                                                                          | Eased by row 8's fix (was 3.43)                                       | O-24, O-22 |
| 4  | Hadley cells weak and narrow                                | 55 and 45; 28 and 40 coupled; edge 26° to 28°                                             | 80 and 72; 32–34°                     | Not investigated                                                                                                                                                                                                  | Not started                                                           | O-50       |
| 5  | Northern jet too far north, southern too fast               | 53°; 37 m/s                                                                               | 37°; 28 m/s                           | Not investigated; the top layer's shape (row 10) may add                                                                                                                                                          | Not started                                                           | O-42       |
| 6  | Arctic ice melts out in summer                              | 0.8 M km² at its least (coupled)                                                          | 4.3                                   | Not investigated; the winter side is row 2                                                                                                                                                                        | Not started                                                           | O-36, O-38 |
| 7  | Land too cold, and its pattern                              | 281.9 K; 281.0 coupled; map RMSE 3.2 K (10,242), 4.4 coupled                              | 282.4; 0                              | The mean: the land gives the air more heat since row 8's fix, and coupled the cold north (row 2) adds. The pattern: not investigated                                                                              | Mean out of tolerance since 2026-11-23                                | O-61, O-42 |
| 8  | Surface gives too little sensible heat                      | 14.5 W/m²; latent 94.8                                                                    | 20.7; 82                              | Was: the whole bottom layer taken as well mixed. The rest: not investigated                                                                                                                                       | Fix adopted (was 8.1); rest open                                      | O-61       |
| 9  | Layers 2 to 4 too warm, so the planet loses 2 W/m² too much | +2.5, +1.7, +1.4 K; clear-sky outgoing longwave 267.9; net −1.2 (−2.0 at 10,242)          | 0; 266.0; +1.0                        | Not found. Layer 2 is 4 to 8 K too warm at 30° to 60° in both hemispheres (there before); row 8's fix added about 0.9 K at every latitude (convection's share of the rain fell from 0.57 to 0.44). Not tuned away | Open; out of tolerance since 2026-11-23                               | O-68, O-63 |
| 10 | Top layer's shape                                           | tropics +5.6 K, polar caps −12 to −13 K                                                   | 0                                     | One layer above σ 0.25 without the stratosphere's circulation                                                                                                                                                     | Limit, accepted                                                       | O-60       |
| 11 | Feedback to warming too strong                              | 2.45 W/m² per K; 2.1 K per CO₂ doubling                                                   | 1.7                                   | High cloud thins and low cloud grows with warming                                                                                                                                                                 | Limit, accepted 2026-11-23                                            | O-25       |
| 12 | Too little cloud cover                                      | 0.595                                                                                     | 0.674                                 | Two sheets cannot give both the cover and the longwave the clouds send down; the longwave was chosen                                                                                                              | Limit, trade accepted 2026-11-23                                      | O-25       |
| 13 | Hot columns lose too much heat                              | 350 W/m² at 330 K                                                                         | flat near 280–300 (theory, unchecked) | The single top layer warms with the surface; matters for hot worlds                                                                                                                                               | Watching                                                              | O-65       |

## On target, to be kept

Checked after every adopted change, on both grids (2,562; 10,242): absorbed sunlight (241.5
W/m²; 240.4), cloud effects (25.2 and −45.7; 24.6 and −46.5), downward longwave at the
surface (343.0 against 341.5; 344.3) and its clear-sky part (309.8 against 311.0; 310.5),
the top layer's temperature (215.33 K; 215.06), the humidity of layers 2 to 6 (1.07, 0.91,
0.96, 1.09, 1.02 of NCEP's), precipitable water (24.81 kg/m²; 25.30), the forcing of
doubled CO₂ (3.81 ± 0.08 W/m²; 3.87). At 10,242 cells the downward longwave and the
precipitable water sit just outside their tolerances (by 0.8 W/m² and 0.14 kg/m²). Coupled:
the tropical ocean (300.01 K against 300.19). The coupled globe (288.63 against 288.28) is
not counted: it is right by cancellation (row 1).

Out of tolerance since the surface-air change, and now rows above: the net at the top and
the clear-sky outgoing longwave (row 9), land temperature (row 7), and coupled the Arctic
Ocean's annual mean (256.6 K against 261.95, row 2; the 262.8 before it was a warm autumn
cancelling a cold late winter).

## Exit rule

Not agreed yet: which rows must be within which tolerance, and which stay as limits, for
M2.16 to close.
