# Glossary: `fms-climate`

A companion to [INTRO.md](INTRO.md).

## Models and modelling

- **GCM (general circulation model):** a model that gets a planet's climate by stepping
  the equations of moving air, heat and water forward in time on a grid, weather included.
- **Dynamical core:** the part of a GCM that moves the air, solving the equations of
  motion (the "primitive equations") for wind, pressure, heat and moisture.
- **Column physics:** what happens inside one vertical column of air and below the grid's
  scale (radiation, clouds, convection, the surface), given by simplified formulas that
  papers call parameterizations.
- **Prognostic variable:** a quantity the model steps forward in time and must save to
  resume, such as surface pressure or wind.
- **Diagnostic:** a quantity worked out from the state for output alone, which here never
  changes a run.
- **Tendency:** the rate of change that one process adds to a prognostic variable in a
  step.
- **Forcing:** what drives the dynamics from outside them, which in the code is the
  heating, moistening and drag the column physics hands the core (the `Forcing` trait).
- **Anchored constant:** a constant fixed from physics or observations outside any run,
  and never adjusted to improve a result.
- **Closure:** a constant standing for detail the model cannot resolve, fitted in runs
  against the one thing it controls.
- **Spin-up:** the first years of a run, thrown away, in which the model leaves its
  artificial start and settles into its own climate.
- **Jump:** this project's shortcut in spin-up, which moves the slow ocean ahead by
  repeating one year's change many times over.
- **Coupled and prescribed-sea runs:** a coupled run computes its own ocean and sea ice,
  while a prescribed-sea run holds the sea's temperature and ice at given values to judge
  the atmosphere alone.
- **Aquaplanet:** a world with no land, used as a clean test because its mean climate
  should depend on latitude alone.
- **Monthly normals:** each month of the year averaged over several years, which is the
  climate as distinct from one year's weather.
- **Zonal mean:** an average round a circle of latitude, "zonal" meaning east–west and
  "meridional" north–south.

## The planet and its orbit

- **Insolation:** the sunlight reaching the top of the atmosphere at a place and time, in
  W/m².
- **Obliquity:** the tilt of the planet's axis from the upright of its orbit, which
  causes the seasons.
- **Eccentricity and perihelion:** how far the orbit is from a circle, and the point on
  it nearest the star.
- **Coriolis parameter (`f`) and `β`:** how strongly moving air and water feel the
  planet's rotation at a latitude (not at all at the equator), and how fast that changes
  with latitude.

## The grid

- **Icosahedral grid:** a mesh made by subdividing an icosahedron's faces onto the
  sphere, which gives cells of nearly equal size and no crowding at the poles.
- **SCVT (spherical centroidal Voronoi tessellation):** a mesh in which each cell is the
  region nearest its centre and each centre is its cell's centroid, reached by Lloyd's
  iteration.
- **C-grid:** a layout that keeps scalars at cell centres and, at each edge, only the
  wind's component across that edge.
- **TRiSK:** the discrete operators for a C-grid on a Voronoi mesh that conserve mass and
  energy, named for Thuburn, Ringler, Skamarock and Klemp.
- **Grid imprint:** a false pattern in the results that follows the mesh and not the
  physics.

## The atmosphere's state and equations

- **σ (sigma) coordinate:** height measured as pressure over surface pressure, so that
  layers follow the terrain, from 1 at the ground to 0 at the top.
- **Hydrostatic balance:** the assumption that the pressure at any height is the weight
  of the air above, which holds for motions much wider than they are tall.
- **Potential temperature (θ):** the temperature air would have if brought to a reference
  pressure with no heat gained or lost, which dry motion conserves and the model
  therefore carries in place of temperature.
- **Exner function (Π):** the function of pressure that turns potential temperature into
  temperature.
- **Geopotential:** gravity times height, whose surface value is how the dynamics see the
  terrain.
- **Specific humidity (`q`):** the mass of water vapour per mass of air.
- **Vorticity:** the local spin of the air, which with the planet's own spin and the
  layer's thickness makes the potential vorticity that the flow conserves.
- **Shallow-water equations:** the equations of one thin layer of fluid on a rotating
  sphere, the simplest test bed for a dynamical core.
- **Gravity waves:** fast waves in the air's layers, restored by gravity, that carry
  little of the weather yet limit the time step.

## Time stepping and numerics

- **Courant number:** the share of a cell the fastest signal crosses in one step, which a
  stable scheme keeps below about 1.
- **Semi-implicit scheme:** a time scheme that treats the gravity waves implicitly, so
  that the wind and not the waves limits the step, at the cost of a linear solve.
- **Helmholtz problem:** that linear solve, one for each vertical mode (an independent
  pattern of the layers moving together).
- **Leapfrog and the RAW filter:** a scheme that steps from the previous time level over
  the current one, and the Robert–Asselin–Williams filter that stops its odd and even
  steps drifting apart.
- **Hyperdiffusion:** a ∇⁴ smoothing that removes noise at the grid's scale and barely
  touches larger features.
- **Flux-corrected transport:** a way to carry humidity with the wind that makes no new
  peaks and no negative values.

## Radiation

- **Shortwave and longwave:** sunlight (visible and near-infrared), and the infrared that
  the surface and the air emit.
- **Albedo:** the share of sunlight a surface or cloud reflects.
- **Top of the atmosphere (TOA):** where the planet's energy budget is counted, as
  sunlight absorbed against longwave lost.
- **Outgoing longwave radiation (OLR):** the heat the planet emits to space.
- **Clear-sky:** a radiation figure computed as if there were no clouds, so that the
  clouds' share can be told apart.
- **Radiative–convective equilibrium:** the steady state of a single column that
  radiation cools and convection heats, from which every cold start begins.

## Moisture, clouds and convection

- **Lapse rate:** how fast temperature falls with height, about 6.5 K per km on Earth.
- **Convection:** the overturning of a column too warm below for the air above it, which
  reaches high and rains when deep and only mixes the low layers when shallow.
- **Betts–Miller scheme:** the model's convection, which relaxes an unstable column over
  about two hours towards the profile of a rising parcel and rains out the surplus water.
- **Large-scale condensation:** rain that forms when a whole layer of a cell grows too
  humid, with no convection.
- **Inversion:** a layer in which temperature rises with height, which caps the mixing
  below it.
- **Entrainment:** the drawing of air from above into the turbulent layer below.

## The surface

- **Boundary layer:** the lowest kilometre or so of air, stirred by turbulence from the
  surface, which here is the model's bottom layer.
- **Sensible and latent heat flux:** the heat the surface gives the air by warming it
  directly, and the heat it gives as water vapour, released where the vapour condenses.
- **Roughness length:** a height that says how rough a surface is to the wind, larger
  for land than for water or ice.
- **Wind stress:** the drag of the wind on the surface, which drives the ocean's
  currents.
- **Skin temperature:** the temperature of the surface itself, which radiates and
  exchanges heat, as distinct from the air above and the soil below.
- **2 m air temperature:** the air's temperature at the height of a weather station's
  thermometer, which is what observations and climate classes use.
- **Tile:** one of the surfaces sharing a climate cell (ocean, sea ice, land), each with
  its own temperature and fluxes, blended by area.
- **Soil bucket:** the simplest soil-water model, a store per cell that rain and snowmelt
  fill and evaporation empties, more slowly as it dries.
- **Runoff:** the water the soil cannot hold, which leaves towards the rivers.
- **Surface resistance:** the hindrance that plants and soil put on water vapour leaving
  the land, so that land evaporates less than open water.
- **Dry brightening:** this project's optional rule that land which is dry through the
  year reflects more sunlight, as deserts do.
- **Ice sheet and bedrock:** a thick, bright, lasting cover of ice on land, and the solid
  ground under it.
- **Sea ice:** frozen sea water afloat on the ocean, which here grows and melts in place
  and does not drift.
- **Sub-grid relief:** the hills inside one climate cell, which wring rain out of rising
  air and slow the wind.

## The ocean

- **Slab ocean:** an ocean kept as one or two layers of water per cell that store heat,
  its currents given by formulas and not by solving the water's motion.
- **Mixed layer:** the top tens of metres of the sea, stirred to one temperature by the
  wind, which trades heat with the air while the deep layer under it changes slowly.
- **Ekman transport:** the drift of surface water at right angles to the wind, a result
  of the planet's rotation, with colder water welling up from below where it parts.
- **Sverdrup transport:** the north–south flow that the twist of the wind (its curl)
  drives in the ocean.
- **Gyre:** the basin-wide loop of current the winds drive, such as the North Atlantic's.
- **Western boundary current:** the narrow, fast side of a gyre on the west of its basin,
  such as the Gulf Stream.
- **Stommel model:** the simplest theory of a steady gyre, the wind's twist balanced by
  `β` and friction, which is solved here for every basin.
- **Gent–McWilliams eddies:** a formula for the net effect of swirls too small for the
  grid, which carry heat so as to flatten the ocean's tilted surfaces of equal
  temperature.

## Circulation

- **Westerly and easterly:** winds are named for where they blow from, so a westerly
  blows towards the east.
- **Hadley cell:** the overturning of the tropics, in which air rises near the equator,
  moves poleward aloft, sinks near 30° and returns along the surface.
- **Trade winds:** the steady easterly surface winds of the tropics, which are the Hadley
  cell's return flow.
- **Rain belt:** the band of heavy rain near the equator where the trades meet and air
  rises, which follows the sun through the year (the literature's ITCZ).
- **Dry belts:** the latitudes near 20° to 35° where the Hadley cell's air sinks and the
  deserts lie.
- **Jet:** a narrow band of strong westerly wind aloft, with a belt of surface westerlies
  under one that the weather systems drive.
- **Baroclinic instability:** the way a temperature contrast between equator and pole on
  a rotating planet breaks into the travelling highs and lows of mid-latitude weather.
- **Eddies:** the flow's departures from its zonal mean, the transient ones being weather
  systems and the stationary ones the fixed patterns that mountains and coasts set.
- **Mass streamfunction:** a field whose contours follow the mean flow and whose
  differences give the mass carried between them, used for the overturning cells and the
  gyres.

## Climate classes and vegetation

- **Downscaling:** taking a field from the coarse climate grid to the fine terrain grid
  and adding detail from what is known there, such as a cell's height.
- **Köppen–Geiger classification:** the standard scheme that gives each place one of
  thirty climate classes in five groups (tropical, arid, temperate, cold, polar) from its
  monthly temperature and precipitation, by the rules of Peel et al. (2007).
- **Biome:** a broad kind of natural vegetation that a climate supports, such as tundra,
  savanna or rainforest, of which there are twelve here.
- **Moisture index:** this project's measure of how much of the air's demand for water
  the soil meets in the months warm enough for growth, which separates desert, shrub,
  grass and forest.

## Rivers and lakes

- **Flow routing:** deciding from the terrain's heights alone which neighbour each cell's
  water runs to (its receiver).
- **Priority-Flood:** an algorithm that floods the terrain inward from the sea in order
  of height, so that every cell gets a way down to the coast.
- **Pit and hollow:** a cell with no lower neighbour, and the depression round it in
  which water must pool before it moves on.
- **Sill:** the lowest point of a hollow's rim, where it spills when full.
- **Basin:** on land, all the ground that drains to one river mouth, and in the ocean,
  one connected body of water between coasts.
- **Drainage area:** the area upstream of a cell, whose large values trace the rivers.
- **Discharge:** the volume of water passing a point of a river each second, in m³/s.
- **Closed basin:** a basin whose water never reaches the sea and ends in a lake or a dry
  pan, where evaporation takes it (also called endorheic).
- **Open lake, closed lake and dry pan:** a lake that fills its hollow and spills over
  the sill, one that evaporation holds below the sill, and a pit that keeps no standing
  water.
- **Open-water evaporation:** what a free water surface would evaporate under a cell's
  weather, which sets how large a lake its inflow can keep.

## Test cases and reference data

- **Williamson test cases:** the standard shallow-water problems with known behaviour
  (Williamson et al. 1992), used to check a dynamical core on the sphere.
- **Held–Suarez benchmark:** a dry core driven by a simple pull towards a set temperature
  and by friction, whose resulting climate is compared between models.
- **BOMEX and DYCOMS:** two measured cases, of trade-wind cumulus and of marine
  stratocumulus, run in a single column to check the boundary layer and shallow clouds.
- **Turned Earth:** Earth's terrain rotated to put another point at the north pole, which
  gives real terrain under an unfamiliar climate.
- **ERA5:** a reconstruction of past weather made by fitting a weather model to
  observations (a reanalysis), the reference for temperature and rain.
- **CERES:** satellite measurements of the sunlight Earth reflects and the longwave it
  emits.
- **ETOPO:** a global dataset of land heights and sea-floor depths, the source of Earth's
  heightmap and bedrock.
