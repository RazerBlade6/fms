//! Diagnostics of the column physics, read from what it holds and never
//! fed back: the extra cell fields for comparing a run with observations
//! (surface radiation, the surface's net heat, the 10 m wind as a vector,
//! clear-sky fluxes at the top, large-scale rain, layer humidities) and each
//! layer's heating by process ([`HEATING_TERMS`]).

use super::*;
use crate::forcing::{LayerHeating, layer_name};

/// The terms of [`ColumnPhysics::heating_by_process`], in order.
/// `clear_shortwave` and `clear_longwave` are not part of `physics_total`,
/// which is the sum of the others.
pub const HEATING_TERMS: [&str; 10] = [
    "shortwave",
    "longwave",
    "clear_shortwave",
    "clear_longwave",
    "convection",
    "condensation",
    "boundary_layer",
    "top_bound",
    "dissipation",
    "physics_total",
];

impl ColumnPhysics<'_> {
    /// The diagnostic cell fields, appended to
    /// [`cell_fields`](Forcing::cell_fields)' own.
    pub(super) fn diagnostic_fields(&self) -> Vec<CellField> {
        let n = self.levels.count();
        let cells = self.land_fraction.len();
        let field = |name, description, units, values| CellField {
            name,
            description,
            units,
            values,
        };
        // The 10 m wind along the bottom layer's wind at the last physics
        // step, which is the opposite of the surface stress (every tile's
        // stress is along it).
        let wind_10m = |north: bool| -> Vec<f64> {
            self.surface
                .iter()
                .map(|s| {
                    let stress = fms_math::hypot(s.stress_east, s.stress_north);
                    if stress > 0.0 {
                        let along = if north { s.stress_north } else { s.stress_east };
                        -s.wind * along / stress
                    } else {
                        0.0
                    }
                })
                .collect()
        };
        let mut fields = vec![
            field(
                "atm.wind_10m_east",
                "Eastward 10 m wind (the 10 m speed without gusts along the bottom layer's wind)",
                "m s-1",
                wind_10m(false),
            ),
            field(
                "atm.wind_10m_north",
                "Northward 10 m wind (the 10 m speed without gusts along the bottom layer's wind)",
                "m s-1",
                wind_10m(true),
            ),
            field(
                "rad.clear_outgoing_longwave",
                "Outgoing longwave radiation under clear skies",
                "W m-2",
                self.clear.iter().map(|f| f.outgoing).collect(),
            ),
            field(
                "rad.clear_absorbed_shortwave",
                "Absorbed sunlight under clear skies",
                "W m-2",
                self.clear.iter().map(|f| f.absorbed).collect(),
            ),
            field(
                "rad.surface_downward_longwave",
                "Downward longwave at the surface",
                "W m-2",
                self.radiation.iter().map(|f| f.surface_down).collect(),
            ),
            field(
                "rad.clear_surface_downward_longwave",
                "Downward longwave at the surface under clear skies",
                "W m-2",
                self.clear.iter().map(|f| f.surface_down).collect(),
            ),
            field(
                "rad.surface_downward_shortwave",
                "Sunlight reaching the surface, direct and diffuse, before its albedo",
                "W m-2",
                self.shortwave.iter().map(|s| s.surface_down[0]).collect(),
            ),
            field(
                "rad.surface_upward_longwave",
                "Longwave the surface emits, its tiles' as its heat budget counts them",
                "W m-2",
                (0..cells).map(|i| self.surface_emission(i)).collect(),
            ),
            field(
                "atm.surface_net_heat",
                "Net heat into the surface: absorbed sunlight and downward longwave less \
                 emission, sensible and latent heat and fusion, its tiles weighted by area",
                "W m-2",
                (0..cells).map(|i| self.surface_net_heat(i)).collect(),
            ),
            field(
                "atm.large_scale_precipitation",
                "Large-scale precipitation: condensation less re-evaporation",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| {
                        (m.condensed.iter().sum::<f64>() - m.reevaporated.iter().sum::<f64>()) * DAY
                    })
                    .collect(),
            ),
        ];
        for k in 0..n {
            fields.push(field(
                layer_name("atm.relative_humidity", k + 1),
                "Layer-mean relative humidity, as the moist physics uses it",
                "1",
                self.moist.iter().map(|m| m.relative_humidity[k]).collect(),
            ));
        }
        fields
    }

    /// Each tile's share of cell `i` now.
    fn tile_weights(&self, i: usize) -> [f64; 3] {
        let f = self.land_fraction[i];
        let ice = if f < 1.0 {
            self.ocean.ice_fraction(i)
        } else {
            0.0
        };
        let mut w = [0.0; 3];
        w[OCEAN] = (1.0 - f) * (1.0 - ice);
        w[LAND] = f;
        w[ICE] = (1.0 - f) * ice;
        w
    }

    /// The longwave tile `tile` of cell `i` emits as the surface's heat
    /// budget counts it ([`Forcing::advance`]): the land's and the ice's at
    /// their skins now, the open water's from the last radiation call.
    fn tile_emission(&self, i: usize, tile: usize) -> f64 {
        match tile {
            LAND => black_body(self.land_temperature[i]),
            ICE => black_body(self.surface[i].ice_skin),
            _ => self.tile_radiation[i].longwave_up[tile],
        }
    }

    /// Cell `i`'s emission, its tiles weighted by area.
    fn surface_emission(&self, i: usize) -> f64 {
        let w = self.tile_weights(i);
        (0..3)
            .filter(|&t| w[t] > 0.0)
            .map(|t| w[t] * self.tile_emission(i, t))
            .sum()
    }

    /// Net heat into cell `i`'s surface (W m⁻²), its tiles weighted by area,
    /// each as [`Forcing::advance`] counts it: the fusion of snow falling on
    /// open water, of sea ice evaporating and of snow on land evaporating.
    /// The last is taken as all the land's evaporation wherever there is
    /// snow or snowfall (the step that clears a pack takes less). Melting
    /// on land stays within the surface and is not counted.
    fn surface_net_heat(&self, i: usize) -> f64 {
        let w = self.tile_weights(i);
        let (s, m) = (&self.surface[i], &self.moist[i]);
        let down = self.radiation[i].surface_down;
        (0..3)
            .filter(|&t| w[t] > 0.0)
            .map(|t| {
                let flux = s.tiles[t];
                let fusion = match t {
                    OCEAN => FUSION_HEAT * m.snow,
                    ICE => FUSION_HEAT * flux.evaporation.max(0.0),
                    _ if self.snow[i] > 0.0 || m.snow > 0.0 => {
                        FUSION_HEAT * flux.evaporation.max(0.0)
                    }
                    _ => 0.0,
                };
                w[t] * (self.tile_radiation[i].shortwave[t] + down
                    - self.tile_emission(i, t)
                    - flux.sensible
                    - LATENT_HEAT * flux.evaporation
                    - fusion)
            })
            .sum()
    }

    /// Each layer's heating by process ([`HEATING_TERMS`], K day⁻¹) under
    /// what the physics holds now and `state`'s winds and surface pressure:
    /// what the next tendency evaluation adds if the held physics isn't
    /// rerun. As in [`Forcing::add_tendency`], with the Exner functions of
    /// its last call: radiation, split into shortwave and longwave (the
    /// rest); the moist physics, split into convection (the rest) and
    /// condensation (large-scale condensation less re-evaporation, with
    /// the bottom layer's rain from the sub-grid hills and the freezing of
    /// the snow); the surface's sensible heat, entrainment across the
    /// boundary layer's top and the land's and ice's emission beyond the
    /// last radiation call's; and the kinetic energy the drag and mixing
    /// remove; and `top_bound`, the heat of the bound on the transport
    /// across the bottom layer's top
    /// ([`SurfaceLayerParams::top_excess`](crate::surface_layer::SurfaceLayerParams::top_excess)),
    /// and with
    /// [`RadiationParams::top_interface_profile`](crate::radiation::RadiationParams::top_interface_profile)
    /// also the heat of the transport across the top layer's base at the
    /// in-layer profile's value, into layer 1 and out of the top layer
    /// ([`TopInterface`](crate::radiation::TopInterface)).
    pub(super) fn heating_by_process(&self, state: &LayeredState) -> LayerHeating {
        let n = self.levels.count();
        let lowest = n - 1;
        let above = lowest - 1;
        let cells = state.ps.len();
        let (g, cp) = (self.gravity, self.gas.heat_capacity);
        let ds = self.levels.dsigma();
        const TERMS: usize = HEATING_TERMS.len();
        let mut values = vec![0.0; cells * n * TERMS];
        // The drag's and mixing's heating of the bottom layer, from the
        // last tendency evaluation's wind tendencies: `Θ` rates times Π.
        let mut dissipation = vec![0.0; cells];
        let ones = vec![1.0; cells * n];
        let from = [
            (lowest, &state.u[lowest][..], &self.du_low[..]),
            (above, &state.u[above][..], &self.du_up[..]),
        ];
        self.heating.add_each_with_exner(
            &ones,
            &self.ops,
            &state.ps,
            from,
            lowest,
            &mut dissipation,
        );
        // The transport across the top layer's base, with
        // `radiation.top_interface_profile`.
        let interface = self
            .params
            .radiation
            .top_interface_profile
            .then(|| TopInterface::new(&self.params.radiation, self.gas, &self.levels, g));
        // Cell by cell, side by side.
        let per_cell = n * TERMS;
        values
            .par_chunks_mut(per_cell)
            .with_min_len(PHYSICS_COLUMNS * 8)
            .enumerate()
            .for_each(|(i, cell)| {
                let ps = state.ps[i];
                let (r, c, sw) = (&self.radiation[i], &self.clear[i], &self.shortwave[i]);
                let (s, m) = (&self.surface[i], &self.moist[i]);
                let held = self.moist_ps[i];
                let theta = |k: usize| state.theta_ps[k][i] / ps;
                let entrained = s.entrainment
                    * cp
                    * self.interface_exner[i * n + above]
                    * (self.top.entrained_theta(theta(above)) - theta(lowest));
                let interface_heat = interface.as_ref().map(|interface| {
                    let column = i * n..(i + 1) * n;
                    top_interface_heat(
                        interface,
                        &self.ops,
                        state,
                        (&self.exner[column.clone()], &self.interface_exner[column]),
                        i,
                    )
                });
                for k in 0..n {
                    // W m⁻² to K day⁻¹.
                    let per_flux = g / (cp * ds[k] * ps) * DAY;
                    let shortwave = sw.layers[0][k] * per_flux;
                    let longwave = (r.layers[k] - sw.layers[0][k]) * per_flux;
                    // The moist physics' rates (K s⁻¹ at its own pressure).
                    let mass = ds[k] * held / g;
                    let mut condensed = LATENT_HEAT * (m.condensed[k] - m.reevaporated[k]);
                    let mut boundary = 0.0;
                    if k == lowest {
                        condensed += LATENT_HEAT * m.orographic + FUSION_HEAT * m.snow;
                        boundary = s.sensible + entrained;
                        let f = self.land_fraction[i];
                        if f > 0.0 {
                            boundary += f
                                * (black_body(self.land_temperature[i])
                                    - self.tile_radiation[i].longwave_up[LAND]);
                        }
                        let ice = (1.0 - f) * self.ocean.ice_fraction(i);
                        if ice > 0.0 {
                            boundary += ice
                                * (black_body(s.ice_skin)
                                    - self.tile_radiation[i].longwave_up[ICE]);
                        }
                    } else if k == above {
                        boundary = -entrained;
                    }
                    let condensation = condensed / (cp * mass);
                    let per_rate = held / ps * DAY;
                    let convection = (m.temperature[k] - condensation) * per_rate;
                    let condensation = condensation * per_rate;
                    let boundary = boundary * per_flux;
                    let dissipated = if k == lowest {
                        dissipation[i] / ps * DAY
                    } else {
                        0.0
                    };
                    // The bound on the transport across the bottom layer's
                    // top: its heat into the bottom layer, out of the one
                    // above.
                    let mut top_bound = if self.top.is_active() && (k == lowest || k == above) {
                        let heat = self
                            .top
                            .heat(&self.ops, state, i, self.exner[i * n + lowest])
                            * per_flux;
                        if k == lowest { heat } else { -heat }
                    } else {
                        0.0
                    };
                    // And the transport across the top layer's base: its
                    // heat into layer 1, out of the top layer.
                    if let Some(heat) = interface_heat {
                        if k == 1 {
                            top_bound += heat * per_flux;
                        } else if k == 0 {
                            top_bound -= heat * per_flux;
                        }
                    }
                    let total = shortwave
                        + longwave
                        + convection
                        + condensation
                        + boundary
                        + top_bound
                        + dissipated;
                    let row = [
                        shortwave,
                        longwave,
                        sw.layers[1][k] * per_flux,
                        (c.layers[k] - sw.layers[1][k]) * per_flux,
                        convection,
                        condensation,
                        boundary,
                        top_bound,
                        dissipated,
                        total,
                    ];
                    cell[k * TERMS..(k + 1) * TERMS].copy_from_slice(&row);
                }
            });
        LayerHeating {
            names: &HEATING_TERMS,
            layers: n,
            values,
        }
    }
}

/// Append `split`'s values for a column of `layers` layers to a restart
/// row: each sky's layer heating, then each sky's sunlight at the surface.
pub(super) fn push_split_row(split: &ShortwaveSplit, layers: usize, row: &mut Vec<f64>) {
    for sky in &split.layers {
        row.extend_from_slice(&sky[..layers]);
    }
    row.extend(split.surface_down);
}

/// The split of a row written by [`push_split_row`].
pub(super) fn split_from_row(row: &[f64], layers: usize) -> ShortwaveSplit {
    let mut split = ShortwaveSplit::default();
    for (j, sky) in split.layers.iter_mut().enumerate() {
        sky[..layers].copy_from_slice(&row[j * layers..(j + 1) * layers]);
    }
    split.surface_down = [row[2 * layers], row[2 * layers + 1]];
    split
}
