//! World generators: plate layout, noise, heightmap import.
//!
//! So far: importing a global heightmap ([`heightmap::load`]) and resampling it
//! onto the terrain grid ([`resample()`]), plus the sub-grid terrain statistics
//! the climate grid derives from it ([`TerrainStats`]), which take land and
//! sea from the sea mask ([`SeaMask`]); an idealized [`Continent`] for
//! developing the land surface; and [`Turn`], a rigid rotation that puts a
//! chosen point of a terrain at the world's north pole
//! ([`resample_turned`]).
//!
//! See `docs/climate/DESIGN.md` for the design.

pub mod heightmap;
pub mod idealized;
pub mod raster;
pub mod resample;
pub mod sea;
pub mod subgrid;
pub mod turn;

pub use heightmap::{HeightmapError, LoadOptions, load};
pub use idealized::Continent;
pub use raster::{Raster, RasterError, Reduce};
pub use resample::{resample, resample_low, resample_low_turned, resample_turned};
pub use sea::{MIN_SEA_FRACTION, PlacedSeaLevel, SeaBody, SeaMask, place_sea_level, sea_share};
pub use subgrid::TerrainStats;
pub use turn::Turn;
