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

## Overnight log, 2026-11-23 to 24

Decisions taken without the user during the unattended night (23:50 to 07:50), newest
last, for review. Nothing here changed a default or a pinned test. Experiments are in
`output/m2.16.5/polar/` (not in git); numbers are in OBSERVATIONS under the entries cited.

1. **The monthly heat budget was not built.** The plan for row 2 began with it. The
   energy budget of the polar cap from output already on disk (top of the atmosphere
   against CERES, surface against NCEP) answered the first question, so the time went to
   experiments instead.
2. **Row 2 widened into a fault of the whole planet (O-70).** Against CERES the tropics
   gain 12 to 31 W/m² too little at the top while the latitudes beyond 50° lose 13 to 40
   too little, and in the coupled runs the heat carried poleward by atmosphere and ocean
   together is 27 to 35% below what CERES implies (4.2 PW against 5.7 at 40° N, 3.7
   against 5.7 at 40° S). The cold polar winter is where that shows most. I took this as
   the thing to work on rather than a polar fix alone. (My first figure for the atmosphere
   alone, a quarter to a third too little, leaned on NCEP's surface fluxes and overstated
   it; against published estimates it is nearer a tenth in the south and a fifth in the
   north.)
3. **A new mechanism is being built, off by default: `radiation.sun_angle`.** The
   shortwave used one fixed sun angle for the beam's path and none in reflection, so cloud,
   clear air and water reflected a low sun no more than a high one. Formulas from
   two-stream theory and a published water albedo; no new fitted constant. My choice to
   put the beam's path and the reflection under one parameter.
4. **The bound on the bottom layer's top gets a derived value in tests: 0.0085, not the
   0.04 chosen by hand at 10,242 cells (O-58).** It is how far a layer's potential
   temperature at that interface is from its mean when the layer follows 6.5 K/km through
   its mean, the profile the radiation and the surface air already use. One year at 10,242
   cells, nothing refitted: the Arctic winter's surface error goes from −7.0 to −2.8 K and
   the largest jump across the interface from 54 to 36 K. It costs sensible heat (14.4 to
   10.1 W/m²). My choice to test a value of an existing parameter rather than new code; if
   it is kept, the code should derive it from the layers at the switch of defaults.
5. **Weaker surface drag and thinner cloud sheets were tried and dropped** as levers for
   the polar winter (one year each at 2,562 cells): drag changes the winds but not the
   stress or the heat carried; the high sheet's longwave blanket warms the polar surface
   (so it is not the cause, though it is three times CERES's there); the low sheet's
   longwave cooling of the bottom layer is real but worth 1 K.
6. **A third mechanism is being built, off by default: `moisture.clouds.inversion_cover`.**
   Sun angle alone removed about a fifth of the pattern error at the top; most of the rest
   is low cloud in the wrong places (as much in the tropics as at 50° to 70°). The low
   sheet's cover is multiplied by Wood & Bretherton's (2006) observed dependence on the
   strength of the inversion above the boundary layer, 0.14 + 0.06 per kelvin, with their
   numbers as constants, not parameters. My choice of the product with the humidity ramp
   over the alternatives (a maximum of the two, or the regression alone).
7. **One refit chain for the night, on whatever passes its own test.** The rule is one
   mechanism, then the chain; a chain takes about three hours, so each mechanism is tested
   alone first (prescribed sea, then coupled at 2,562 cells) and the chain runs once.
8. **The bound and the entrainment are being made one consistent mechanism, off by
   default: `surface_layer.top_profile` (O-72).** The entrainment's speed is computed from
   the jump at the boundary layer's top, but the air it brings down was given the layer
   above's mean temperature and humidity, so it carried two to four times the heat of its
   own theory and dried the bottom layer too much. With the switch on, both the resolved
   flow and the entrained air carry the leaving layer's value at the interface, from the
   in-layer profile; no number is chosen. This replaces decision 4's hand-set 0.0085. A
   proxy with existing parameters (the bound at 0.0085 and the entrainment constant
   halved) kept the global budget within about 1 W/m² while warming the bottom layer of
   the polar winter by 2 K.
9. **Sun angle and the inversion cover are not adopted; they stay built and off.** Coupled
   at 2,562 cells with sun angle alone the Arctic Ocean goes from 1.7 to 11.4 K too cold,
   with 8.5 M km² of ice left in summer (observed 4.3) and northern land 2.5 K too cold,
   while the Southern Ocean improves by only 2 K. The sunlight the high latitudes absorbed
   in excess (14 to 17 W/m² at 50° to 90° N, gone with sun angle) was standing in for
   heat the model does not carry there. Correct radiation on top of weak transport gives
   worse maps, so both wait for the transport (rows 1, 4, 5 and O-43, O-50). A closures
   refit for the two, started as evidence on the cloud pattern, was stopped after three
   evaluations to free the machine; it has no result.
10. **`surface_layer.top_profile` passed its first test and goes to the coupled and
    fine-grid tests.** One year at 2,562 cells, nothing refitted: sensible heat 14.5 to
    18.2 W/m² (observed 20.7), rain at 20° to 30° 2.95 to 2.77 mm/day, cloud cover 0.59 to
    0.64, the humidity of layer 5 from 1.09 to 0.96 of NCEP's, the Arctic winter's surface
    from 3.2 K too cold to 0.4 K too warm. Costs: the bottom layer 0.3 K colder, the net at
    the top 1.5 W/m² lower before the closures are refitted.
11. **The thin top layer was tried again, as a test only.** O-50 names the layers as what
    limits the winds, and O-62 parked six layers with a thin top layer after a blow-up at
    10,242 cells. With today's top-layer physics, at 2,562 cells, that set gives a southern
    jet of 27.6 m/s at 47° S (observed 28.0 at 49.5°; 37 m/s on the working layers) and a
    rain map correlated 0.72 with GPCP (0.60). I am rerunning the 10,242-cell case that
    blew up. Changing the layers is not mine to decide: the radiation's constants and the
    references are built on the working layers.
12. **`surface_layer.top_profile` goes to the refit chain.** At 10,242 cells (one year,
    nothing refitted) it repeats the 2,562-cell test: sensible heat 14.4 to 17.3 W/m², the
    Arctic winter's surface from 7.0 to 3.8 K too cold, the largest jump 54 to 38 K, the
    net at the top 1.5 W/m² lower. Coupled and unrefitted it cools the globe by 2.2 K (more
    low cloud), so it cannot be judged coupled before the closures are refitted. If the
    chain keeps the rows that must be kept, it goes into the working set.
13. **The thin top layer no longer blows up, and the evidence is being gathered for a
    decision that is the user's.** Two years at 10,242 cells with the sea prescribed ran
    clean (it blew up on day 156 before today's top-layer physics): southern jet 28.5 m/s
    (observed 28.0; 38.5 on the working layers), sea-level pressure map error 4.0 hPa
    (5.2), rain map correlation 0.72 (0.57), northern stress 0.071 N/m² (0.055; observed
    0.074). The constants were not refitted for those layers. A nine-year coupled run at
    10,242 cells is the stability check. I ran this before the chain because it bears on
    what the chain's result is worth: a change of layers would mean refitting again.
