//! An 8-bit greyscale copy of a heightmap, for making test worlds with
//! terraces.
//!
//! ```sh
//! cargo run --release -p fms-worldgen --example quantise -- IN.tif OUT.png [--width 4096]
//! ```
//!
//! Reads `IN` (GeoTIFF or PNG, as `fms_worldgen::load` does; a PNG needs
//! `--range MIN,MAX`), averaged in blocks no finer than the output's pixels,
//! and writes a `width × width/2` equirectangular PNG: each pixel the
//! raster's bilinear value at its centre, linear between the raster's lowest
//! value (black) and highest (white), rounded to 256 levels. Prints the
//! elevations of black and white, for `--heightmap-range`.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fs::File;
use std::io::BufWriter;
use std::path::PathBuf;
use std::process::ExitCode;

use fms_grid::coords::from_lat_lon;
use fms_worldgen::{LoadOptions, load};

const USAGE: &str = "usage: quantise IN OUT.png [--width N] [--range MIN,MAX (for a PNG IN)]";

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("quantise: {e}\n{USAGE}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), String> {
    let mut paths = Vec::new();
    let mut width = 4096usize;
    let mut range = None;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--width" => {
                width = args
                    .next()
                    .and_then(|v| v.parse().ok())
                    .filter(|&w: &usize| w >= 2)
                    .ok_or("--width takes a whole number of at least 2")?;
            }
            "--range" => {
                let v = args.next().ok_or("--range takes MIN,MAX")?;
                let (lo, hi) = v.split_once(',').ok_or("--range takes MIN,MAX")?;
                let parse = |s: &str| s.trim().parse::<f64>().map_err(|e| e.to_string());
                range = Some((parse(lo)?, parse(hi)?));
            }
            _ => paths.push(PathBuf::from(a)),
        }
    }
    let [input, output] = &paths[..] else {
        return Err("give IN and OUT".into());
    };
    let height = width / 2;
    let raster = load(
        input,
        &LoadOptions {
            png_range: range,
            target_spacing: Some(TAU / width as f64),
            ..LoadOptions::default()
        },
    )
    .map_err(|e| e.to_string())?;
    let (lo, hi) = raster
        .data()
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
            (lo.min(f64::from(v)), hi.max(f64::from(v)))
        });
    if hi <= lo {
        return Err(format!("{} is flat at {lo} m", input.display()));
    }
    let mut pixels = vec![0u8; width * height];
    for (i, p) in pixels.iter_mut().enumerate() {
        let (x, y) = (i % width, i / width);
        let lat = FRAC_PI_2 - PI * (y as f64 + 0.5) / height as f64;
        let lon = -PI + TAU * (x as f64 + 0.5) / width as f64;
        let v = raster.sample(from_lat_lon(lat, lon));
        *p = ((v - lo) / (hi - lo) * 255.0).round().clamp(0.0, 255.0) as u8;
    }
    let file = File::create(output).map_err(|e| format!("{}: {e}", output.display()))?;
    let mut encoder = png::Encoder::new(BufWriter::new(file), width as u32, height as u32);
    encoder.set_color(png::ColorType::Grayscale);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
    writer
        .write_image_data(&pixels)
        .map_err(|e| e.to_string())?;
    writer.finish().map_err(|e| e.to_string())?;
    println!(
        "{} read at {}×{}, written at {width}×{height} to {}",
        input.display(),
        raster.width(),
        raster.height(),
        output.display()
    );
    println!("black {lo} m, white {hi} m: --heightmap-range={lo},{hi}");
    println!("step {} m", (hi - lo) / 255.0);
    Ok(())
}
