//! Flow routing on the icosahedral grid: where each cell's water goes, the
//! depressions it meets on the way and what flows through every cell.
//!
//! Shared by `fms-climate`'s hydrology (`fms-hydro`) and `fms-geo`'s erosion
//! (`docs/geo/PLAN.md` §4.3). It knows a mesh, a height per cell and which
//! cells are outlets, and nothing of climate.
//!
//! See `docs/climate/PLAN.md` §4.4 for the design.
