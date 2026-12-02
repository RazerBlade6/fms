//! Climate statistics, and what is read off them: fields of the climate grid
//! on the terrain grid ([`downscale`]), rolling monthly normals
//! ([`monthly`]), the Köppen–Geiger class of a year of them ([`koppen`]) and
//! the biome a climate supports ([`biome`]).
//!
//! Nothing here feeds back on a run. See `docs/climate/PLAN.md` §4.5 for the
//! design.

pub mod biome;
pub mod downscale;
pub mod koppen;
pub mod monthly;
