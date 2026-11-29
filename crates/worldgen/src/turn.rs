//! Turning a terrain on the sphere: a rigid rotation that carries a chosen
//! point of the terrain to the world's north pole.
//!
//! The point is given in the terrain's own latitude `φ` and longitude `λ`.
//! The rotation turns the terrain about the horizontal axis
//! `a = (sin λ, −cos λ, 0)` by `90° − φ`, which moves the point
//! `n = (cos φ cos λ, cos φ sin λ, sin φ)` to `z = (0, 0, 1)` along its own
//! meridian. It is built from the two orthonormal triads it maps onto each
//! other, `R = [a | z | a×z] · [a | n | a×n]ᵀ`, and a point of the world
//! reads the terrain at `Rᵀ · p`. So:
//!
//! - the terrain's point `(φ, λ)` is at the world's north pole;
//! - the terrain's north pole is at the world's latitude `φ`, longitude
//!   `λ + 180°`;
//! - the two points of the terrain's equator at longitudes `λ ± 90°` stay
//!   where they are.
//!
//! A latitude of exactly 90° is no turn: [`Turn::new`] gives `None`, and
//! nothing is rotated.

use fms_grid::SphereMesh;
use glam::DVec3;

/// A rigid rotation from a terrain's frame to the world's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Turn {
    /// Rows of `R`: world = `R` · terrain.
    to_world: [DVec3; 3],
    /// Rows of `Rᵀ`: terrain = `Rᵀ` · world.
    to_terrain: [DVec3; 3],
}

impl Turn {
    /// The turn that puts the terrain's point at `lat_deg` north,
    /// `lon_deg` east (degrees, in the terrain's own latitude and
    /// longitude) at the world's north pole. `None` for a latitude of
    /// exactly 90: no turn. An error unless the latitude is finite and
    /// within −90..=90 and the longitude finite (any value).
    pub fn new(lat_deg: f64, lon_deg: f64) -> Result<Option<Self>, String> {
        check_north_pole(lat_deg, lon_deg)?;
        if lat_deg == 90.0 {
            return Ok(None);
        }
        let (sin_lat, cos_lat) = fms_math::sin_cos(lat_deg.to_radians());
        let (sin_lon, cos_lon) = fms_math::sin_cos(lon_deg.to_radians());
        let a = DVec3::new(sin_lon, -cos_lon, 0.0);
        let n = DVec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat);
        let a_n = DVec3::new(-cos_lon * sin_lat, -sin_lon * sin_lat, cos_lat);
        let z = DVec3::Z;
        let a_z = DVec3::new(-cos_lon, -sin_lon, 0.0);
        // R = W · Tᵀ with W = [a | z | a×z] and T = [a | n | a×n] as
        // columns: R_ij = a_i a_j + z_i n_j + (a×z)_i (a×n)_j.
        let row = |i: usize| a[i] * a + z[i] * n + a_z[i] * a_n;
        let to_world = [row(0), row(1), row(2)];
        let to_terrain = [
            DVec3::new(to_world[0].x, to_world[1].x, to_world[2].x),
            DVec3::new(to_world[0].y, to_world[1].y, to_world[2].y),
            DVec3::new(to_world[0].z, to_world[1].z, to_world[2].z),
        ];
        Ok(Some(Self {
            to_world,
            to_terrain,
        }))
    }

    /// Where the terrain's point `p` lies in the world: `R · p`.
    pub fn world_from_terrain(&self, p: DVec3) -> DVec3 {
        let [r0, r1, r2] = self.to_world;
        DVec3::new(r0.dot(p), r1.dot(p), r2.dot(p))
    }

    /// The terrain's point under the world's point `p`: `Rᵀ · p`.
    pub fn terrain_from_world(&self, p: DVec3) -> DVec3 {
        let [r0, r1, r2] = self.to_terrain;
        DVec3::new(r0.dot(p), r1.dot(p), r2.dot(p))
    }

    /// [`terrain_from_world`](Self::terrain_from_world) of each of `points`.
    pub fn terrain_points(&self, points: &[DVec3]) -> Vec<DVec3> {
        points.iter().map(|&p| self.terrain_from_world(p)).collect()
    }

    /// The terrain's points under `mesh`'s cell centres and its vertices,
    /// in that order: the mesh taken into the terrain's frame.
    pub fn terrain_mesh_points(&self, mesh: &SphereMesh) -> (Vec<DVec3>, Vec<DVec3>) {
        (
            self.terrain_points(mesh.cell_centers()),
            self.terrain_points(mesh.vertices()),
        )
    }
}

/// A north pole (degrees, in the terrain's latitude and longitude) is a
/// finite latitude within −90..=90 and a finite longitude.
pub fn check_north_pole(lat_deg: f64, lon_deg: f64) -> Result<(), String> {
    if !(lat_deg.is_finite() && (-90.0..=90.0).contains(&lat_deg)) {
        return Err(format!(
            "the latitude is a finite number of degrees within -90..90, not {lat_deg}"
        ));
    }
    if !lon_deg.is_finite() {
        return Err(format!(
            "the longitude is a finite number of degrees, not {lon_deg}"
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_grid::coords::{from_lat_lon, to_lat_lon};

    const POLES: [(f64, f64); 7] = [
        (0.0, 0.0),
        (-90.0, 0.0),
        (37.0, -122.0),
        (89.999, 10.0),
        (-45.0, 200.0),
        (12.5, 720.0 + 33.0),
        (-89.0, -179.0),
    ];

    fn point(lat_deg: f64, lon_deg: f64) -> DVec3 {
        from_lat_lon(lat_deg.to_radians(), lon_deg.to_radians())
    }

    fn close(a: DVec3, b: DVec3, tolerance: f64) -> bool {
        (a - b).length() < tolerance
    }

    #[test]
    fn the_point_goes_to_the_pole_and_the_pole_to_its_meridian() {
        for (lat, lon) in POLES {
            let turn = Turn::new(lat, lon).unwrap().unwrap();
            let at = |p: DVec3| turn.world_from_terrain(p);
            // The terrain's point is at the world's north pole.
            assert!(close(at(point(lat, lon)), DVec3::Z, 1e-12), "{lat},{lon}");
            // The terrain's north pole is at latitude LAT, longitude LON + 180.
            assert!(
                close(at(DVec3::Z), point(lat, lon + 180.0), 1e-12),
                "{lat},{lon}: {:?}",
                at(DVec3::Z)
            );
            // The equator's points at LON ± 90 do not move.
            for side in [-90.0, 90.0] {
                let p = point(0.0, lon + side);
                assert!(close(at(p), p, 1e-12), "{lat},{lon} {side}");
            }
        }
    }

    #[test]
    fn the_turned_earth_moves_its_poles_to_the_equator() {
        let turn = Turn::new(0.0, 0.0).unwrap().unwrap();
        let at = |lat, lon| to_lat_lon(turn.world_from_terrain(point(lat, lon)));
        let degrees = |(lat, lon): (f64, f64)| (lat.to_degrees(), lon.to_degrees());
        let near =
            |(a, b): (f64, f64), (c, d): (f64, f64)| (a - c).abs() < 1e-10 && (b - d).abs() < 1e-10;
        // 0° N 90° E stays; the north pole goes to 0° N 180° E, the south
        // pole to 0° N 0° E.
        assert!(near(degrees(at(0.0, 90.0)), (0.0, 90.0)));
        let north = degrees(at(90.0, 0.0));
        assert!(near((north.0, north.1.abs()), (0.0, 180.0)), "{north:?}");
        assert!(near(degrees(at(-90.0, 0.0)), (0.0, 0.0)));
        assert!(close(turn.world_from_terrain(DVec3::Z), -DVec3::X, 1e-15));
        assert!(close(turn.world_from_terrain(-DVec3::Z), DVec3::X, 1e-15));
        assert!(close(turn.world_from_terrain(DVec3::X), DVec3::Z, 1e-15));
    }

    #[test]
    fn a_turn_keeps_lengths_and_angles_and_undoes_itself() {
        for (lat, lon) in POLES {
            let turn = Turn::new(lat, lon).unwrap().unwrap();
            // Orthonormal rows, and a proper rotation.
            let rows = turn.to_world;
            for i in 0..3 {
                for j in 0..3 {
                    let expected = if i == j { 1.0 } else { 0.0 };
                    assert!(
                        (rows[i].dot(rows[j]) - expected).abs() < 1e-14,
                        "{lat},{lon}: rows {i},{j}"
                    );
                }
            }
            assert!((rows[0].cross(rows[1]).dot(rows[2]) - 1.0).abs() < 1e-14);
            for p in [
                DVec3::new(0.3, -0.5, 0.81).normalize(),
                DVec3::new(-2.0, 1.0, 0.5),
                DVec3::Y,
            ] {
                let there = turn.world_from_terrain(p);
                assert!((there.length() - p.length()).abs() < 1e-14 * p.length());
                assert!(close(turn.terrain_from_world(there), p, 1e-14 * p.length()));
                assert!(close(
                    turn.world_from_terrain(turn.terrain_from_world(p)),
                    p,
                    1e-14 * p.length()
                ));
                let q = DVec3::new(0.1, 0.9, -0.2);
                let angle = p.dot(q) / (p.length() * q.length());
                let turned = there.dot(turn.world_from_terrain(q))
                    / (there.length() * turn.world_from_terrain(q).length());
                assert!((angle - turned).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn a_latitude_of_90_is_no_turn_and_bad_values_are_refused() {
        for lon in [0.0, 123.0, -400.0] {
            assert_eq!(Turn::new(90.0, lon), Ok(None));
        }
        assert!(Turn::new(-90.0, 0.0).unwrap().is_some());
        for (lat, lon) in [
            (91.0, 0.0),
            (-90.5, 0.0),
            (f64::NAN, 0.0),
            (f64::INFINITY, 0.0),
            (0.0, f64::NAN),
            (0.0, f64::NEG_INFINITY),
        ] {
            assert!(Turn::new(lat, lon).is_err(), "{lat},{lon}");
            assert!(check_north_pole(lat, lon).is_err(), "{lat},{lon}");
        }
    }
}
