# References

Papers, books and datasets cited in the code and docs, with their uses attached.
These are currently only for the `fms-climate` module.

## Grid and numerics

- **Thuburn, J., Ringler, T. D., Skamarock, W. C. & Klemp, J. B. (2009).**
  Numerical representation of geostrophic modes on arbitrarily structured
  C-grids. _J. Comput. Phys._ 228, 8321–8335.
  [doi:10.1016/j.jcp.2009.08.006](https://doi.org/10.1016/j.jcp.2009.08.006)
  — TRiSK weights for the Coriolis term (`crates/grid`).
- **Ringler, T. D., Thuburn, J., Klemp, J. B. & Skamarock, W. C. (2010).**
  A unified approach to energy conservation and potential vorticity dynamics
  for arbitrarily-structured C-grids. _J. Comput. Phys._ 229, 3065–3090.
  [doi:10.1016/j.jcp.2009.12.007](https://doi.org/10.1016/j.jcp.2009.12.007)
  — the energy-conserving TRiSK operators and shallow-water scheme.
- **Perot, B. (2000).** Conservation properties of unstructured staggered mesh
  schemes. _J. Comput. Phys._ 159, 58–89.
  [doi:10.1006/jcph.2000.6424](https://doi.org/10.1006/jcph.2000.6424)
  — reconstructing vectors from edge normal components.
- **Peixoto, P. S. (2016).** Accuracy analysis of mimetic finite volume
  operators on geodesic grids and a consistent alternative. _J. Comput.
  Phys._ 310, 127–160.
  [doi:10.1016/j.jcp.2015.12.058](https://doi.org/10.1016/j.jcp.2015.12.058)
  — why the operators' errors don't converge at the pentagons
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-1).
- **Skilling, J. (2004).** Programming the Hilbert curve. _AIP Conf. Proc._
  707, 381–387. (No DOI confirmed.) — the Hilbert-curve cell ordering.
- **Zalesak, S. T. (1979).** Fully multidimensional flux-corrected transport
  algorithms for fluids. _J. Comput. Phys._ 31, 335–362.
  [doi:10.1016/0021-9991(79)90051-2](<https://doi.org/10.1016/0021-9991(79)90051-2>)
  — the positive-definite humidity transport.
- **Robert, A. (1969).** The integration of a spectral model of the atmosphere
  by the implicit method. _Proc. WMO/IUGG Symposium on Numerical Weather
  Prediction_, Tokyo, VII-19–24. (No DOI.) — semi-implicit time stepping.
- **Simmons, A. J., Hoskins, B. J. & Burridge, D. M. (1978).** Stability of
  the semi-implicit method of time integration. _Mon. Wea. Rev._ 106,
  405–412.
  [doi:10.1175/1520-0493(1978)106<0405:SOTSIM>2.0.CO;2](<https://doi.org/10.1175/1520-0493(1978)106%3C0405:SOTSIM%3E2.0.CO;2>)
  (DOI from citing papers' reference lists.) — why the semi-implicit
  reference state is isothermal and warm.
- **Williams, P. D. (2009).** A proposed modification to the Robert–Asselin
  time filter. _Mon. Wea. Rev._ 137, 2538–2546.
  [doi:10.1175/2009MWR2724.1](https://doi.org/10.1175/2009MWR2724.1)
  — the RAW filter on the leapfrog steps.

## Dynamical core and benchmarks

- **Phillips, N. A. (1954).** Energy transformations and meridional
  circulations associated with simple baroclinic waves in a two-level,
  quasi-geostrophic model. _Tellus_ 6, 273–286.
  [doi:10.1111/j.2153-3490.1954.tb01123.x](https://doi.org/10.1111/j.2153-3490.1954.tb01123.x)
  — the two-level model and its baroclinic instability.
- **Arakawa, A. & Suarez, M. J. (1983).** Vertical differencing of the
  primitive equations in sigma coordinates. _Mon. Wea. Rev._ 111, 34–45.
  [doi:10.1175/1520-0493(1983)111<0034:VDOTPE>2.0.CO;2](<https://doi.org/10.1175/1520-0493(1983)111%3C0034:VDOTPE%3E2.0.CO;2>)
  — the energy-conserving vertical discretization, for any number of layers.
- **Holton, J. R.** _An Introduction to Dynamic Meteorology._ Academic Press.
  (Textbook.) — two-level quasi-geostrophic theory (§8.2).
- **Williamson, D. L., Drake, J. B., Hack, J. J., Jakob, R. &
  Swarztrauber, P. N. (1992).** A standard test set for numerical
  approximations to the shallow water equations in spherical geometry.
  _J. Comput. Phys._ 102, 211–224.
  [doi:10.1016/S0021-9991(05)80016-6](<https://doi.org/10.1016/S0021-9991(05)80016-6>)
  — shallow-water test cases 2, 5 and 6.
- **Held, I. M. & Suarez, M. J. (1994).** A proposal for the intercomparison
  of the dynamical cores of atmospheric general circulation models. _Bull.
  Amer. Meteor. Soc._ 75, 1825–1830.
  [doi:10.1175/1520-0477(1994)075<1825:APFTIO>2.0.CO;2](<https://doi.org/10.1175/1520-0477(1994)075%3C1825:APFTIO%3E2.0.CO;2>)
  — the dry dynamical-core benchmark.
- **Walker, C. C. & Schneider, T. (2006).** Eddy influences on Hadley
  circulations: Simulations with an idealized GCM. _J. Atmos. Sci._ 63,
  3333–3350.
  [doi:10.1175/JAS3821.1](https://doi.org/10.1175/JAS3821.1)
  (DOI from Crossref; the paper doesn't print it.) — Hadley-cell strength and
  extent in a dry GCM across rotation rates, to compare the overturning
  against (M2 step 14).
- **Frierson, D. M. W., Lu, J. & Chen, G. (2007).** Width of the Hadley cell
  in simple and comprehensive general circulation models. _Geophys. Res.
  Lett._ 34, L18804.
  [doi:10.1029/2007GL031115](https://doi.org/10.1029/2007GL031115)
  — the Hadley-cell edge as the zero of the 500 hPa streamfunction (M2
  step 14).
- **Kaspi, Y. & Showman, A. P. (2015).** Atmospheric dynamics of terrestrial
  exoplanets over a wide range of orbital and atmospheric parameters.
  _Astrophys. J._ 804, 60.
  [doi:10.1088/0004-637X/804/1/60](https://doi.org/10.1088/0004-637X/804/1/60)
  — a moist aquaplanet's circulation across rotation rates, to compare the
  slow and fast rotators against (M2 step 14).
- **Chemke, R. & Kaspi, Y. (2015).** The latitudinal dependence of
  atmospheric jet scales and macroturbulent energy cascades. _J. Atmos.
  Sci._ 72, 3891–3907.
  [doi:10.1175/JAS-D-15-0007.1](https://doi.org/10.1175/JAS-D-15-0007.1)
  — the number and spacing of jets against rotation rate (M2 step 14).

## Radiation

- **Manabe, S. & Wetherald, R. T. (1967).** Thermal equilibrium of the
  atmosphere with a given distribution of relative humidity. _J. Atmos.
  Sci._ 24, 241–259.
  [doi:10.1175/1520-0469(1967)024<0241:TEOTAW>2.0.CO;2](<https://doi.org/10.1175/1520-0469(1967)024%3C0241:TEOTAW%3E2.0.CO;2>)
  — the relative-humidity profile shape.
- **Myhre, G., Highwood, E. J., Shine, K. P. & Stordal, F. (1998).** New
  estimates of radiative forcing due to well mixed greenhouse gases.
  _Geophys. Res. Lett._ 25, 2715–2718.
  [doi:10.1029/98GL01908](https://doi.org/10.1029/98GL01908)
  — the CO₂ forcing the radiation is calibrated to.
- **Wilson, D. J. & Gea-Banacloche, J. (2012).** Simple model to estimate the
  contribution of atmospheric CO₂ to the Earth's greenhouse effect. _Am. J.
  Phys._ 80, 306.
  [doi:10.1119/1.3681188](https://doi.org/10.1119/1.3681188)
  — the CO₂ band-wing model.
- **Jeevanjee, N., Seeley, J. T., Paynter, D. & Fueglistaler, S. (2021).** An
  analytical model for spatially varying clear-sky CO₂ forcing. _J.
  Climate_ 34, 9463–9480.
  [doi:10.1175/JCLI-D-19-0756.1](https://doi.org/10.1175/JCLI-D-19-0756.1)
  — logarithmic CO₂ forcing from the band edges.
- **Alduchov, O. A. & Eskridge, R. E. (1996).** Improved Magnus form
  approximation of saturation vapor pressure. _J. Appl. Meteor._ 35,
  601–609.
  [doi:10.1175/1520-0450(1996)035<0601:IMFAOS>2.0.CO;2](<https://doi.org/10.1175/1520-0450(1996)035%3C0601:IMFAOS%3E2.0.CO;2>)
  — the saturation vapour pressure over water and ice.
- **Koll, D. D. B. & Cronin, T. W. (2018).** Earth's outgoing longwave radiation
  linear due to H₂O greenhouse effect. _Proc. Natl. Acad. Sci._ 115 (41),
  10293–10298.
  [doi:10.1073/pnas.1809868115](https://doi.org/10.1073/pnas.1809868115)
  — the near-linear clear-sky outgoing longwave against surface temperature
  (about 2.2 W/m² per K) that the longwave constants are anchored to.
- **Kiehl, J. T. & Trenberth, K. E. (1997).** Earth's annual global mean energy
  budget. _Bull. Amer. Meteor. Soc._ 78 (2), 197–208.
  [doi:10.1175/1520-0477(1997)078<0197:EAGMEB>2.0.CO;2](<https://doi.org/10.1175/1520-0477(1997)078%3C0197:EAGMEB%3E2.0.CO;2>)
  — shortwave absorbed in the atmosphere by gas (Table 4) and the clear-sky
  greenhouse effect by gas (Table 3), for the ozone and CO₂ constants.
- **Lacis, A. A. & Hansen, J. E. (1974).** A parameterization for the absorption
  of solar radiation in the Earth's atmosphere. _J. Atmos. Sci._ 31 (1), 118–133.
  [doi:10.1175/1520-0469(1974)031<0118:APFTAO>2.0.CO;2](<https://doi.org/10.1175/1520-0469(1974)031%3C0118:APFTAO%3E2.0.CO;2>)
  — the pressure-scaled water amount for water vapour's absorption of
  sunlight, behind `radiation.shortwave_pressure_path` (off by default; O-78).
  Cited from memory of the paper; not in `docs/sources/`.
- **Goldblatt, C., Robinson, T. D., Zahnle, K. J. & Crisp, D. (2013).** Low
  simulated radiation limit for runaway greenhouse climates. _Nature Geosci._
  6, 661–667. [doi:10.1038/ngeo1892](https://doi.org/10.1038/ngeo1892)
  (corrigendum: _Nature Geosci._ 7, 931,
  [doi:10.1038/ngeo2296](https://doi.org/10.1038/ngeo2296))
  — line-by-line clear-sky outgoing longwave and absorbed sunlight of moist
  columns from 250 to 400 K at the surface (their Fig. 4): the benchmark for
  hot columns. Its model output
  ([archive](https://static-content.springer.com/esm/art%3A10.1038%2Fngeo1892/MediaObjects/41561_2013_BFngeo1892_MOESM249_ESM.zip),
  revised 7 August 2014; for testing radiation codes, with a citation; the
  author's copyright, not redistributed here) gives the fluxes on 40 levels.
- **Goldblatt, C. & Watson, A. J. (2012).** The runaway greenhouse:
  implications for future climate change, geoengineering and planetary
  atmospheres. _Phil. Trans. R. Soc. A_ 370, 4197–4216.
  [doi:10.1098/rsta.2012.0004](https://doi.org/10.1098/rsta.2012.0004)
  — the limits on a moist atmosphere's outgoing longwave, and the cold trap's
  weakening as the surface warms.

## Moisture, convection and clouds

- **Manabe, S., Smagorinsky, J. & Strickler, R. F. (1965).** Simulated
  climatology of a general circulation model with a hydrologic cycle. _Mon.
  Wea. Rev._ 93, 769–798.
  [doi:10.1175/1520-0493(1965)093<0769:SCOAGC>2.3.CO;2](<https://doi.org/10.1175/1520-0493(1965)093%3C0769:SCOAGC%3E2.3.CO;2>)
  — moist convective adjustment.
- **Betts, A. K. (1986).** A new convective adjustment scheme. Part I:
  Observational and theoretical basis. _Quart. J. Roy. Meteor. Soc._ 112,
  677–691.
  [doi:10.1002/qj.49711247307](https://doi.org/10.1002/qj.49711247307)
  — Betts–Miller convection.
- **Frierson, D. M. W. (2007).** The dynamics of idealized convection schemes
  and their effect on the zonally averaged tropical circulation. _J. Atmos.
  Sci._ 64, 1959–1976.
  [doi:10.1175/JAS3935.1](https://doi.org/10.1175/JAS3935.1)
  — the simplified Betts–Miller scheme (deep and shallow, energy
  conserving); its slab-ocean aquaplanet's Hadley circulation, to compare
  the aquaplanets against (M2 step 14).
- **Molteni, F. (2003).** Atmospheric simulations using a GCM with simplified
  physical parametrizations. I: Model climatology and variability in
  multi-decadal experiments. _Clim. Dyn._ 20, 175–191.
  [doi:10.1007/s00382-002-0268-2](https://doi.org/10.1007/s00382-002-0268-2)
  — SPEEDY: clouds from relative humidity and convective rain. How it takes
  the surface air from its lowest layer is in its web Appendix A, not in the
  paper ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Molteni, F. & Kucharski, F.** Description of the ICTP AGCM (SPEEDY),
  version 41: Appendix A, model equations and parameters. ICTP, Trieste;
  <http://users.ictp.it/~kucharsk/speedy_description/km_ver41_appendixA.pdf>
  (no DOI). — its section B.6: with one layer for the boundary layer, the
  near-surface air takes the lowest level's relative humidity at an
  extrapolated temperature, the rule of `surface_layer.air_humidity_profile`
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85, O-86).
- **Vavrus, S. & Waliser, D. (2008).** An improved parameterization for
  simulating Arctic cloud amount in the CCSM3 climate model. _J. Climate._
  [doi:10.1175/2008JCLI2299.1](https://doi.org/10.1175/2008JCLI2299.1)
  — "freeze-dry": low cloud thins in air below 3 g/kg of water vapour.

## Surface and boundary layer

- **Allen, R. G., Pereira, L. S., Raes, D. & Smith, M. (1998).** Crop evapotranspiration:
  Guidelines for computing crop water requirements. FAO Irrigation and Drainage Paper 56,
  Food and Agriculture Organization of the United Nations, Rome. ISBN 92-5-104219-5; it
  has no DOI.
  — the reference grass's surface resistance of 70 s/m (`land.surface_resistance`), and
  the air pressure, the psychrometric constant and the saturation curve's slope (its
  eqs. 7, 8 and 13) of `scripts/anchor_land_albedo.py`.
- **Geleyn, J.-F. (1988).** Interpolation of wind, temperature and humidity values from
  model levels to the height of measurement. _Tellus A_ 40(4), 347–351.
  [doi:10.3402/tellusa.v40i4.11805](https://doi.org/10.3402/tellusa.v40i4.11805)
  — the 2 m temperature's share of the difference between the skin and the 10 m air, its
  eqs. 14 and 20, with the heat's own roughness length in place of its single one
  (`fms-atmos`).
- **Lott, F. & Miller, M. J. (1997).** A new subgrid-scale orographic drag
  parametrization: Its formulation and testing. _Quart. J. Roy. Meteor.
  Soc._ 123, 101–127.
  [doi:10.1002/qj.49712353704](https://doi.org/10.1002/qj.49712353704)
  — planned sub-grid orographic drag (M2 step 10).

## Ocean and sea ice

- **Stommel, H. (1948).** The westward intensification of wind-driven ocean
  currents. _Trans. Amer. Geophys. Union_ 29, 202–206.
  [doi:10.1029/TR029i002p00202](https://doi.org/10.1029/TR029i002p00202)
  — the wind-driven gyre and western boundary currents (M2 step 12).
- **Munk, W. H. (1950).** On the wind-driven ocean circulation. _J. Meteor._
  7, 80–93.
  [doi:10.1175/1520-0469(1950)007<0080:OTWDOC>2.0.CO;2](<https://doi.org/10.1175/1520-0469(1950)007%3C0080:OTWDOC%3E2.0.CO;2>)
  — the gyre with lateral friction (M2 step 12).
- **Gent, P. R. & McWilliams, J. C. (1990).** Isopycnal mixing in ocean
  circulation models. _J. Phys. Oceanogr._ 20, 150–155.
  [doi:10.1175/1520-0485(1990)020<0150:IMIOCM>2.0.CO;2](<https://doi.org/10.1175/1520-0485(1990)020%3C0150:IMIOCM%3E2.0.CO;2>)
  — eddy heat transport in the slab ocean (M2 step 12).
- **Semtner, A. J. (1976).** A model for the thermodynamic growth of sea ice
  in numerical investigations of climate. _J. Phys. Oceanogr._ 6, 379–389.
  [doi:10.1175/1520-0485(1976)006<0379:AMFTTG>2.0.CO;2](<https://doi.org/10.1175/1520-0485(1976)006%3C0379:AMFTTG%3E2.0.CO;2>)
  — zero-layer thermodynamic sea ice (M2 step 11).
- **Codron, F. (2012).** Ekman heat transport for slab oceans. _Clim. Dyn._
  38, 379–389.
  [doi:10.1007/s00382-011-1031-3](https://doi.org/10.1007/s00382-011-1031-3)
  — the two-layer slab ocean with Ekman transport (M2 steps 11–12).
- **Bhatnagar, S., Codron, F., Millour, E., Bolmont, E., Brunetti, M.,
  Kasparian, J., Turbet, M. & Chaverot, G. (2026).** A fast and physically
  grounded ocean model for GCMs: the Dynamical Slab Ocean Model of the
  Generic-PCM (rev. 3423). _Geosci. Model Dev._ 19, 3285–3316.
  [doi:10.5194/gmd-19-3285-2026](https://doi.org/10.5194/gmd-19-3285-2026)
  — the ocean design of M2 steps 11–12 (Sverdrup blend, Gent–McWilliams,
  sea ice albedo) and its aquaplanet benchmark (PLAN §4.3). Its code and run
  settings are archived at
  [doi:10.5281/zenodo.18771594](https://doi.org/10.5281/zenodo.18771594); we
  follow them where they differ from the paper's text.
- **Trenberth, K. E. & Caron, J. M. (2001).** Estimates of meridional
  atmosphere and ocean heat transports. _J. Climate_ 14, 3433–3443.
  [doi:10.1175/1520-0442(2001)014<3433:EOMAAO>2.0.CO;2](<https://doi.org/10.1175/1520-0442(2001)014%3C3433:EOMAAO%3E2.0.CO;2>)
  — observed ocean heat transport by latitude, to check M2 step 12 against.

## Planet, terrain, hydrology and climate classification

- **Berger, A. L. (1978).** Long-term variations of daily insolation and
  Quaternary climatic changes. _J. Atmos. Sci._ 35, 2362–2367.
  [doi:10.1175/1520-0469(1978)035<2362:LTVODI>2.0.CO;2](<https://doi.org/10.1175/1520-0469(1978)035%3C2362:LTVODI%3E2.0.CO;2>)
  — daily-mean insolation.
- **NOAA National Centers for Environmental Information (2022).** ETOPO 2022
  15 Arc-Second Global Relief Model.
  [doi:10.25921/fd45-gt74](https://doi.org/10.25921/fd45-gt74)
  — Earth's heightmap for the benchmarks, and its bedrock relief, which says where the
  land ice starts.
- **Cortial, Y., Peytavie, A., Galin, É. & Guérin, É. (2019).** Procedural
  tectonic planets. _Comput. Graph. Forum_ 38(2), 1–11.
  [doi:10.1111/cgf.13614](https://doi.org/10.1111/cgf.13614)
  — reading for `fms-geo`'s plate tectonics.
- **Barnes, R., Lehman, C. & Mulla, D. (2014).** Priority-flood: An optimal
  depression-filling and watershed-labeling algorithm for digital elevation
  models. _Comput. Geosci._ 62, 117–127.
  [doi:10.1016/j.cageo.2013.04.024](https://doi.org/10.1016/j.cageo.2013.04.024)
  — the flood of the flow routing, its Algorithm 4 with the total order of its §4
  (`fms-routing`).
- **Barnes, R., Callaghan, K. L. & Wickert, A. D. (2020).** Computing water flow through
  complex landscapes – Part 2: Finding hierarchies in depressions and morphological
  segmentations. _Earth Surf. Dynam._ 8, 431–445.
  [doi:10.5194/esurf-8-431-2020](https://doi.org/10.5194/esurf-8-431-2020)
  — the hierarchy of hollows built from the saddles between catchments (`fms-routing`).
- **Barnes, R., Callaghan, K. L. & Wickert, A. D. (2021).** Computing water flow through
  complex landscapes – Part 3: Fill–Spill–Merge: flow routing in depression hierarchies.
  _Earth Surf. Dynam._ 9, 105–121.
  [doi:10.5194/esurf-9-105-2021](https://doi.org/10.5194/esurf-9-105-2021)
  — filling, spilling and merging in that hierarchy; here for a steady supply and loss
  instead of a volume (`fms-routing`).
- **Dai, A. & Trenberth, K. E. (2002).** Estimates of freshwater discharge from
  continents: Latitudinal and seasonal variations. _J. Hydrometeorol._ 3(6), 660–687.
  [doi:10.1175/1525-7541(2002)003<0660:EOFDFC>2.0.CO;2](<https://doi.org/10.1175/1525-7541(2002)003%3C0660:EOFDFC%3E2.0.CO;2>)
  (DOI from Crossref; the paper doesn't print it.)
  — the world's 50 largest rivers, its Table 2: drainage areas and flows at the mouth and
  at the farthest-downstream station (`reference/earth/rivers_dai_trenberth_2002.csv`).
- **Herdendorf, C. E. (1984).** Inventory of the morphometric and limnologic
  characteristics of the large lakes of the world. Ohio State University Sea Grant
  Technical Bulletin OHSU-TB-17, 78 pp.
  [NOAA repository](https://repository.library.noaa.gov/view/noaa/40412) (no DOI)
  — its Table 4: the areas of Baikal and the five Great Lakes that the model's lakes are
  set against ([OBSERVATIONS-2.md](docs/climate/OBSERVATIONS-2.md) O-120).
- **Wang, J., Song, C., Reager, J. T., Yao, F., Famiglietti, J. S., Sheng, Y., MacDonald,
  G. M., Brun, F., Müller Schmied, H., Marston, R. A. & Wada, Y. (2018).** Recent global
  decline in endorheic basin water storages. _Nat. Geosci._ 11, 926–932.
  [doi:10.1038/s41561-018-0265-7](https://doi.org/10.1038/s41561-018-0265-7)
  — closed basins cover a fifth of Earth's land (O-120).
- **Do, H. X., Smith, J. P., Fry, L. M. & Gronewold, A. D. (2020).** Seventy-year long
  record of monthly water balance estimates for Earth's largest lake system. _Sci. Data_
  7, 276.
  [doi:10.1038/s41597-020-00613-z](https://doi.org/10.1038/s41597-020-00613-z)
  — the Great Lakes' rain and evaporation over the lakes, its Tables 3 to 6 (O-119,
  O-120).
- **Fedotov, A., Gnatovsky, R., Blinov, V., Sakirko, M., Domysheva, V. & Stepanova, O.
  (2021).** The current oxygen and hydrogen isotopic status of Lake Baikal. _Water_
  13(23), 3476.
  [doi:10.3390/w13233476](https://doi.org/10.3390/w13233476)
  — Baikal's evaporation and the Angara's outflow, its Table 1 (O-119, O-120).
- **Vanderkelen, I., van Lipzig, N. P. M. & Thiery, W. (2018).** Modelling the water
  balance of Lake Victoria (East Africa) – Part 1: Observational analysis. _Hydrol. Earth
  Syst. Sci._ 22, 5509–5525.
  [doi:10.5194/hess-22-5509-2018](https://doi.org/10.5194/hess-22-5509-2018)
  — Victoria's evaporation, its Table 1 (O-119).
- **Bouchez, C., Goncalves, J., Deschamps, P., Vallet-Coulomb, C., Hamelin, B., Doumnang,
  J.-C. & Sylvestre, F. (2016).** Hydrological, chemical, and isotopic budgets of Lake
  Chad: a quantitative assessment of evaporation, transpiration and infiltration fluxes.
  _Hydrol. Earth Syst. Sci._ 20, 1599–1619.
  [doi:10.5194/hess-20-1599-2016](https://doi.org/10.5194/hess-20-1599-2016)
  — Lake Chad's evaporation (O-119).
- **Penman, H. L. (1948).** Natural evaporation from open water, bare soil and grass.
  _Proc. R. Soc. Lond. A_ 193(1032), 120–145.
  [doi:10.1098/rspa.1948.0037](https://doi.org/10.1098/rspa.1948.0037)
  (DOI from Crossref; the paper doesn't print it.)
  — the combination of a surface's energy balance with turbulent transfer for open water.
  The model's open-water balance is the same balance without the linearisation, and is
  tested against it (`fms-atmos`).
- **Peel, M. C., Finlayson, B. L. & McMahon, T. A. (2007).** Updated world map
  of the Köppen–Geiger climate classification. _Hydrol. Earth Syst. Sci._
  11, 1633–1644.
  [doi:10.5194/hess-11-1633-2007](https://doi.org/10.5194/hess-11-1633-2007)
  — the Köppen–Geiger criteria (its Table 1), with its worked example and its land shares
  as checks of the classifier (M3). Its own map at 0.1°, from the paper's supplement, is
  the second Earth map a run is scored against (`scripts/build_peel_koppen.py`); the map
  is not in the repository.
- **Prentice, I. C., Cramer, W., Harrison, S. P., Leemans, R., Monserud, R. A. &
  Solomon, A. M. (1992).** A global biome model based on plant physiology and dominance,
  soil properties and climate. _J. Biogeogr._ 19(2), 117–134.
  [doi:10.2307/2845499](https://doi.org/10.2307/2845499)
  — the biome rule's growing threshold and five moisture limits are values of its Table 1;
  the rule's measure of moisture and its arrangement of the biomes are the model's own
  ([OBSERVATIONS-2.md](docs/climate/OBSERVATIONS-2.md) O-104).
- **Priestley, C. H. B. & Taylor, R. J. (1972).** On the assessment of surface heat flux
  and evaporation using large-scale parameters. _Mon. Wea. Rev._ 100, 81–92.
  [doi:10.1175/1520-0493(1972)100<0081:OTAOSH>2.3.CO;2](<https://doi.org/10.1175/1520-0493(1972)100%3C0081:OTAOSH%3E2.3.CO;2>)
  — the potential evaporation of `scripts/anchor_land_albedo.py`, with its coefficient 1.26.

## Earth reference climatology

Kept in `reference/earth` (see its SOURCES.md) and compared against by
`scripts/compare_earth.py`.

- **Hersbach, H., Bell, B., Berrisford, P., et al. (2020).** The ERA5 global
  reanalysis. _Q. J. R. Meteorol. Soc._ 146, 1999–2049.
  [doi:10.1002/qj.3803](https://doi.org/10.1002/qj.3803)
  — monthly skin and 2 m temperature, sea-level pressure, 10 m wind, terrain
  and land mask, 1991–2020 (Copernicus Climate Data Store). The observed climate
  file (`scripts/build_observed_climate.py`) is built from its 2 m temperature,
  precipitation, surface height and land mask.
- **Loeb, N. G., Doelling, D. R., Wang, H., Su, W., et al. (2018).** Clouds
  and the Earth's Radiant Energy System (CERES) Energy Balanced and Filled
  (EBAF) top-of-atmosphere (TOA) Edition-4.0 data product. _J. Climate_ 31,
  895–918. [doi:10.1175/JCLI-D-17-0208.1](https://doi.org/10.1175/JCLI-D-17-0208.1)
  — the EBAF method and its global means (Table 5). The data used are EBAF-TOA
  Edition 4.2.1, 2001–2020,
  [doi:10.5067/TERRA-AQUA-NOAA20/CERES/EBAF-TOA_L3B004.2.1](https://doi.org/10.5067/TERRA-AQUA-NOAA20/CERES/EBAF-TOA_L3B004.2.1).
- **Kato, S., Rose, F. G., Rutan, D. A., Thorsen, T. J., Loeb, N. G., Doelling, D. R.,
  Huang, X., Smith, W. L., Su, W. & Ham, S.-H. (2018).** Surface irradiances of Edition
  4.0 Clouds and the Earth's Radiant Energy System (CERES) Energy Balanced and Filled
  (EBAF) data product. _J. Climate_ 31, 4501–4527.
  [doi:10.1175/JCLI-D-17-0523.1](https://doi.org/10.1175/JCLI-D-17-0523.1)
  — the surface product's method. The data used are EBAF Edition 4.2.1 surface fluxes,
  2001–2020,
  [doi:10.5067/TERRA-AQUA-NOAA20/CERES/EBAF_L3B004.2.1](https://doi.org/10.5067/TERRA-AQUA-NOAA20/CERES/EBAF_L3B004.2.1).
  They anchor the dry brightening (`scripts/anchor_land_albedo.py`).
- **Kalnay, E., Kanamitsu, M., Kistler, R., et al. (1996).** The NCEP/NCAR
  40-year reanalysis project. _Bull. Amer. Meteor. Soc._ 77, 437–471.
  [doi:10.1175/1520-0477(1996)077<0437:TNYRP>2.0.CO;2](<https://doi.org/10.1175/1520-0477(1996)077%3C0437:TNYRP%3E2.0.CO;2>)
  — monthly skin temperature, 1991–2020 long-term means from NOAA PSL, as a
  second reanalysis beside ERA5; also its long-term means of the layers, the
  surface fluxes and precipitable water, which the scorecard tables by the
  model's four layers.
- **Taylor, K. E., Williamson, D. & Zwiers, F. (2000).** The sea surface
  temperature and sea-ice concentration boundary conditions for AMIP II
  simulations. PCMDI Report No. 60, Program for Climate Model Diagnosis and
  Intercomparison, Lawrence Livermore National Laboratory. (No DOI.)
  — turning monthly means into a daily series that keeps each month's mean, for
  the prescribed sea (`scripts/build_prescribed_sea.py`).
- **Wild, M., Folini, D., Hakuba, M. Z., et al. (2015).** The energy balance
  over land and oceans: an assessment based on direct observations and CMIP5
  climate models. _Clim. Dyn._ 44, 3393–3429.
  [doi:10.1007/s00382-014-2430-z](https://doi.org/10.1007/s00382-014-2430-z)
  — global and land and ocean means of the surface and top-of-atmosphere energy
  fluxes; the scorecard's published surface budget (sensible and latent heat,
  downward longwave).
- **Adler, R. F., Sapiano, M. R. P., Huffman, G. J., et al. (2018).** The
  Global Precipitation Climatology Project (GPCP) monthly analysis (new
  version 2.3) and a review of 2017 global precipitation. _Atmosphere_ 9, 138.
  [doi:10.3390/atmos9040138](https://doi.org/10.3390/atmos9040138)
  — monthly precipitation, 1991–2020 long-term means from NOAA PSL.
- **Fetterer, F., Knowles, K., Meier, W. & Savoie, M. (2002, updated
  daily).** Sea Ice Index, Version 4 (G02135). National Snow and Ice Data
  Center. [doi:10.7265/N5QJ7F7W](https://doi.org/10.7265/N5QJ7F7W) (the DOI
  the v4 user guide gives for the series; no version-4 DOI confirmed)
  — monthly sea-ice area and extent per hemisphere, and the Arctic pole-hole
  sizes (user guide, Table 8).

## Earth's Arctic, surface fluxes and water cycle

Measurements and budgets the model's Earth is checked against
([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).

- **Perovich, D. K., Grenfell, T. C., Light, B. & Hobbs, P. V. (2002).**
  Seasonal evolution of the albedo of multiyear Arctic sea ice. _J. Geophys.
  Res._ 107(C10), 8044.
  [doi:10.1029/2000JC000438](https://doi.org/10.1029/2000JC000438)
  — measured albedo of snow, bare ice and ponds on multiyear ice through a
  year; checks `ocean.ice.snow_albedo` and `ocean.ice.albedo_limit`
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Perovich, D. K. & Polashenski, C. (2012).** Albedo evolution of seasonal
  Arctic sea ice. _Geophys. Res. Lett._ 39, L08501.
  [doi:10.1029/2012GL051432](https://doi.org/10.1029/2012GL051432)
  — the same for first-year ice
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Warren, S. G., Rigor, I. G., Untersteiner, N., Radionov, V. F., Bryazgin,
  N. N., Aleksandrov, Y. I. & Colony, R. (1999).** Snow depth on Arctic sea
  ice. _J. Climate_ 12, 1814–1829.
  [doi:10.1175/1520-0442(1999)012<1814:SDOASI>2.0.CO;2](<https://doi.org/10.1175/1520-0442(1999)012%3C1814:SDOASI%3E2.0.CO;2>)
  (not printed in the paper; confirmed with Crossref.) — snow depth and mass
  on Arctic sea ice by season
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Serreze, M. C., Barrett, A. P., Slater, A. G., Steele, M., Zhang, J. &
  Trenberth, K. E. (2007).** The large-scale energy budget of the Arctic. _J.
  Geophys. Res._ 112, D11122.
  [doi:10.1029/2006JD008230](https://doi.org/10.1029/2006JD008230)
  — the Arctic's energy budget north of 70° N; the atmosphere's heat import
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Batrak, Y. & Müller, M. (2019).** On the warm bias in atmospheric
  reanalyses induced by the missing snow over Arctic sea-ice. _Nat. Commun._
  10, 4170.
  [doi:10.1038/s41467-019-11975-3](https://doi.org/10.1038/s41467-019-11975-3)
  — reanalyses, ERA5 among them, are too warm at the ice surface in winter
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Kay, J. E. & L'Ecuyer, T. (2013).** Observational constraints on Arctic
  Ocean clouds and radiative fluxes during the early 21st century. _J.
  Geophys. Res. Atmos._ 118, 7219–7236.
  [doi:10.1002/jgrd.50489](https://doi.org/10.1002/jgrd.50489)
  — Arctic Ocean cloud cover and cloud radiative effects at the top and the
  surface ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Dai, A. (2006).** Recent climatology, variability, and trends in global
  surface humidity. _J. Climate_ 19, 3589–3606.
  [doi:10.1175/JCLI3816.1](https://doi.org/10.1175/JCLI3816.1)
  (DOI from Crossref; the paper doesn't print it. The file name says 2005.)
  — observed relative and specific humidity of surface air over land and sea
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Rodell, M., Beaudoing, H. K., L'Ecuyer, T. S., et al. (2015).** The
  observed state of the water cycle in the early twenty-first century. _J.
  Climate_ 28, 8289–8318.
  [doi:10.1175/JCLI-D-14-00555.1](https://doi.org/10.1175/JCLI-D-14-00555.1)
  — precipitation, evaporation and runoff over land and ocean
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
- **Manabe, S. (1969).** Climate and the ocean circulation. I. The
  atmospheric circulation and the hydrology of the Earth's surface. _Mon. Wea.
  Rev._ 97, 739–774.
  [doi:10.1175/1520-0493(1969)097<0739:CATOC>2.3.CO;2](<https://doi.org/10.1175/1520-0493(1969)097%3C0739:CATOC%3E2.3.CO;2>)
  (DOI from Crossref; the paper doesn't print it.) — the soil bucket the land
  model's capacity and critical wetness come from
  ([OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) O-85).
