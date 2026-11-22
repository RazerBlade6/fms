//! `fms-climate run --prescribed-sea FILE`: a year of observed sea
//! temperature and ice cover, read from a file and put onto the climate
//! grid ([`fms_atmos::prescribed_sea::PrescribedSea`]).
//!
//! The file is one ASCII header line, `FMSSEA 1 <nlat> <nlon> <nslices>\n`,
//! then little-endian `f32`s: the sea temperature (K), then the ice cover
//! (0–1), each `nslices × nlat × nlon` in C order (slice, latitude,
//! longitude). The grid is regular and cell-centred, latitudes
//! `−90 + (j + ½)·180/nlat` from south to north and longitudes
//! `−180 + (i + ½)·360/nlon`. Every value is finite, land points filled from
//! the nearest sea. Slice `s` is centred `(s + ½)/nslices` of the year after
//! the northern vernal equinox.
//!
//! Each climate cell takes the area-weighted (cos latitude) mean of the
//! points inside it, or a bilinear sample at its centre if none is
//! ([`fms_worldgen::resample()`]).

use std::path::Path;

use fms_atmos::CellField;
use fms_atmos::prescribed_sea::PrescribedSea;
use fms_grid::SphereMesh;
use fms_ocean::IceParams;
use fms_worldgen::Raster;

/// The file's first word.
const MAGIC: &str = "FMSSEA";
/// The only version there is.
const VERSION: &str = "1";
/// Sea temperatures outside this range (K) are refused as not a sea's.
pub const TEMPERATURE_RANGE: (f32, f32) = (200.0, 350.0);

/// The file's contents, as read.
#[derive(Clone, Debug, PartialEq)]
pub struct SeaFile {
    pub nlat: usize,
    pub nlon: usize,
    pub nslices: usize,
    /// `nslices × nlat × nlon`, south to north.
    pub temperature: Vec<f32>,
    pub cover: Vec<f32>,
}

/// Read and check a prescribed-sea file's `bytes`.
pub fn parse(bytes: &[u8]) -> Result<SeaFile, String> {
    let end = bytes
        .iter()
        .take(256)
        .position(|&b| b == b'\n')
        .ok_or("no header line (`FMSSEA 1 <nlat> <nlon> <nslices>`) at its start")?;
    let header =
        std::str::from_utf8(&bytes[..end]).map_err(|_| "its header line is not text".to_owned())?;
    let words: Vec<&str> = header.split_ascii_whitespace().collect();
    let [magic, version, nlat, nlon, nslices] = words[..] else {
        return Err(format!(
            "its header `{header}` is not `FMSSEA 1 <nlat> <nlon> <nslices>`"
        ));
    };
    if magic != MAGIC {
        return Err(format!(
            "it is not a prescribed-sea file (header `{header}`)"
        ));
    }
    if version != VERSION {
        return Err(format!(
            "it is version {version} of the format; this build reads version {VERSION}"
        ));
    }
    let size = |word: &str, what: &str| -> Result<usize, String> {
        match word.parse::<usize>() {
            Ok(n) if n > 0 => Ok(n),
            _ => Err(format!(
                "its {what} `{word}` is not a positive whole number"
            )),
        }
    };
    let (nlat, nlon, nslices) = (
        size(nlat, "number of latitudes")?,
        size(nlon, "number of longitudes")?,
        size(nslices, "number of slices")?,
    );
    let count = nslices
        .checked_mul(nlat)
        .and_then(|n| n.checked_mul(nlon))
        .filter(|n| *n <= 1 << 30)
        .ok_or("its sizes are too large")?;
    let data = &bytes[end + 1..];
    if data.len() != 2 * count * 4 {
        return Err(format!(
            "{nslices} slices of {nlat} × {nlon} need {} bytes after the header (two fields of 4-byte \
             floats), and it has {}",
            2 * count * 4,
            data.len()
        ));
    }
    let values: Vec<f32> = data
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let (temperature, cover) = values.split_at(count);
    if let Some(k) = values.iter().position(|v| !v.is_finite()) {
        let field = if k < count {
            "sea temperature"
        } else {
            "ice cover"
        };
        return Err(format!("its {field} has a value that is not finite"));
    }
    let (low, high) = TEMPERATURE_RANGE;
    if let Some(t) = temperature.iter().find(|t| !(low..=high).contains(*t)) {
        return Err(format!(
            "its sea temperature has {t} K, outside {low}–{high} K (is it in kelvin?)"
        ));
    }
    if let Some(c) = cover.iter().find(|c| !(0.0..=1.0).contains(*c)) {
        return Err(format!("its ice cover has {c}, outside 0–1"));
    }
    Ok(SeaFile {
        nlat,
        nlon,
        nslices,
        temperature: temperature.to_vec(),
        cover: cover.to_vec(),
    })
}

impl SeaFile {
    /// One slice of `field` on `mesh`'s cells: the area-weighted mean of the
    /// points inside each, else a bilinear sample at its centre.
    fn regrid(&self, field: &[f32], slice: usize, mesh: &SphereMesh) -> Vec<f64> {
        let (nlat, nlon) = (self.nlat, self.nlon);
        let values = &field[slice * nlat * nlon..(slice + 1) * nlat * nlon];
        // A raster's rows run north to south.
        let mut rows = Vec::with_capacity(nlat * nlon);
        for j in (0..nlat).rev() {
            rows.extend_from_slice(&values[j * nlon..(j + 1) * nlon]);
        }
        let raster = Raster::global(nlon, nlat, rows).expect("the sizes match");
        fms_worldgen::resample(&raster, mesh)
    }

    /// The sea on `mesh`'s cells, with ice `thickness` (m) thick.
    pub fn on_cells(&self, mesh: &SphereMesh, thickness: f64) -> PrescribedSea {
        let slices = |field: &[f32]| -> Vec<Vec<f64>> {
            (0..self.nslices)
                .map(|s| self.regrid(field, s, mesh))
                .collect()
        };
        let cover = slices(&self.cover)
            .into_iter()
            .map(|s| s.into_iter().map(|c| c.clamp(0.0, 1.0)).collect())
            .collect();
        PrescribedSea::new(slices(&self.temperature), cover, thickness)
    }
}

/// The sea in the file at `path` on `mesh`'s cells, with ice `thickness`
/// (m) thick.
pub fn load(path: &Path, mesh: &SphereMesh, thickness: f64) -> Result<PrescribedSea, String> {
    let bytes = std::fs::read(path)
        .map_err(|e| format!("--prescribed-sea: cannot read {}: {e}", path.display()))?;
    let file = parse(&bytes)
        .map_err(|e| format!("--prescribed-sea: {} is refused: {e}", path.display()))?;
    Ok(file.on_cells(mesh, thickness))
}

/// A line for the summary: the largest difference, over the cells with
/// ocean (land fraction below 1 in `land`), between the sea the physics
/// holds (`fields`' `ocean.mixed_temperature` and `ocean.ice_fraction`) and
/// `sea`'s values, as the physics takes them (temperature no colder than
/// `ice`'s freezing point, cover within its least and most): at the last
/// radiation step, when they were set, which is one of the `since` times
/// (years into the run) since the one before (the closest of them is
/// taken); and at `now`, which adds what they would have changed by since.
pub fn departure(
    sea: &PrescribedSea,
    ice: &IceParams,
    fields: &[CellField],
    land: &[f64],
    since: &[f64],
    now: f64,
) -> String {
    let field = |name: &str| {
        &fields
            .iter()
            .find(|f| f.name == name)
            .expect("the physics reports its sea")
            .values
    };
    let (held_t, held_c) = (
        field("ocean.mixed_temperature"),
        field("ocean.ice_fraction"),
    );
    let n = sea.cells();
    let largest = |years: f64| {
        let (mut t, mut c) = (vec![0.0; n], vec![0.0; n]);
        sea.at(years.rem_euclid(1.0), &mut t, &mut c);
        let (mut dt, mut dc) = (0.0_f64, 0.0_f64);
        for i in (0..n).filter(|&i| land[i] < 1.0) {
            let cover = if c[i] < ice.min_fraction {
                0.0
            } else {
                c[i].min(ice.max_fraction)
            };
            dt = dt.max((held_t[i] - t[i].max(ice.freezing)).abs());
            dc = dc.max((held_c[i] - cover).abs());
        }
        (dt, dc)
    };
    let (t_set, c_set) = since
        .iter()
        .map(|&years| largest(years))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap_or((f64::NAN, f64::NAN));
    let (t_now, c_now) = largest(now);
    format!(
        "Prescribed sea at the end of the run, over the cells with ocean: largest difference from the \
         file's values at the last radiation step, sea temperature {t_set:.2e} K, ice cover {c_set:.2e}; \
         from those at the end, {t_now:.2e} K and {c_now:.2e}\n"
    )
}

/// The bytes of a prescribed-sea file of `nslices × nlat × nlon` values each
/// of `temperature` and `cover`, for tests.
#[cfg(test)]
pub fn encode(
    nlat: usize,
    nlon: usize,
    nslices: usize,
    temperature: &[f32],
    cover: &[f32],
) -> Vec<u8> {
    let mut bytes = format!("{MAGIC} {VERSION} {nlat} {nlon} {nslices}\n").into_bytes();
    for v in temperature.iter().chain(cover) {
        bytes.extend_from_slice(&v.to_le_bytes());
    }
    bytes
}

#[cfg(test)]
mod tests {
    use super::*;

    fn file(nlat: usize, nlon: usize, nslices: usize) -> (Vec<f32>, Vec<f32>) {
        let n = nlat * nlon * nslices;
        (vec![280.0; n], vec![0.5; n])
    }

    #[test]
    fn a_good_file_reads_back() {
        let (t, c) = file(4, 8, 3);
        let read = parse(&encode(4, 8, 3, &t, &c)).unwrap();
        assert_eq!((read.nlat, read.nlon, read.nslices), (4, 8, 3));
        assert_eq!(read.temperature, t);
        assert_eq!(read.cover, c);
    }

    #[test]
    fn bad_files_are_refused_with_the_reason() {
        let (t, c) = file(4, 8, 3);
        let good = encode(4, 8, 3, &t, &c);
        let err = |bytes: &[u8]| parse(bytes).unwrap_err();
        assert!(err(b"").contains("header"));
        assert!(err(&good[..good.len() - 4]).contains("bytes"));
        let mut other = good.clone();
        other[0] = b'X';
        assert!(err(&other).contains("not a prescribed-sea file"));
        assert!(err(&encode(4, 8, 0, &[], &[])).contains("slices"));
        let mut version = good.clone();
        version[7] = b'2';
        assert!(err(&version).contains("version 2"));
        let (mut hot, mut nan) = (t.clone(), t.clone());
        hot[5] = 30.0;
        assert!(err(&encode(4, 8, 3, &hot, &c)).contains("kelvin"));
        nan[7] = f32::NAN;
        assert!(err(&encode(4, 8, 3, &nan, &c)).contains("not finite"));
        let mut thick = c.clone();
        thick[0] = 1.5;
        assert!(err(&encode(4, 8, 3, &t, &thick)).contains("outside 0–1"));
    }

    #[test]
    fn cells_take_the_points_inside_them_south_to_north() {
        // Temperature rising northward with latitude, on a fine grid.
        let (nlat, nlon) = (90, 180);
        let temperature: Vec<f32> = (0..nlat)
            .flat_map(|j| {
                let lat = -90.0 + (j as f32 + 0.5) * 180.0 / nlat as f32;
                std::iter::repeat_n(280.0 + 0.1 * lat, nlon)
            })
            .collect();
        let cover = vec![0.0; nlat * nlon];
        let sea = SeaFile {
            nlat,
            nlon,
            nslices: 1,
            temperature,
            cover,
        };
        let mesh = SphereMesh::geodesic(8);
        let cells = sea.on_cells(&mesh, 1.5);
        for (i, p) in mesh.cell_centers().iter().enumerate() {
            let lat = fms_grid::coords::to_lat_lon(*p).0.to_degrees();
            let t = cells.temperatures()[i];
            assert!((t - (280.0 + 0.1 * lat)).abs() < 0.3, "{lat}: {t}");
        }
    }
}
