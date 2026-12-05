//! World files: printing and reading back exactly, the parser's rules and
//! errors, and building a world from its settings.

use std::path::{Path, PathBuf};

use fms_planet::{Adjustment, PlanetParams};
use fms_sim::world_file::{self, PLANET_KEYS, WorldFileError, describe_adjustment, parse};
use fms_sim::{GridOptions, Terrain, World, WorldConfig, WorldSettings};

/// A fixed linear congruential generator (Knuth's MMIX constants).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0
    }

    /// Uniform in [0, 1), with 53 random bits.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn read(text: &str) -> Result<WorldSettings, WorldFileError> {
    parse(text, "test.world", Path::new("base"))
}

/// The line a parse error names, and its message.
fn line_error(text: &str) -> (usize, String) {
    match read(text) {
        Err(WorldFileError::Line {
            origin,
            line,
            message,
        }) => {
            assert_eq!(origin, "test.world");
            let shown = read(text).unwrap_err().to_string();
            assert!(
                shown.starts_with(&format!("test.world:{line}: ")),
                "{shown}"
            );
            (line, message)
        }
        other => panic!("{text:?} gave {other:?}"),
    }
}

fn bits(planet: &PlanetParams) -> Vec<u64> {
    PLANET_KEYS.iter().map(|k| k.si(planet).to_bits()).collect()
}

#[test]
fn the_default_world_prints_short_decimals_and_reads_back_to_itself() {
    let default = WorldSettings::default();
    assert_eq!(default.planet, PlanetParams::earth());
    assert_eq!(default.terrain, Terrain::BlankOcean);
    let text = default.to_text();
    for line in [
        "radius = 6371 ",
        "gravity = 9.81 ",
        "solar-day = 24 ",
        "year-days = 365.2422 ",
        "obliquity = 23.44 ",
        "eccentricity = 0.0167 ",
        "perihelion = 282.9 ",
        "luminosity = 1 ",
        "semi-major-axis = 1 ",
        "surface-pressure = 1.01325 ",
        "co2 = 420 ",
    ] {
        assert!(
            text.contains(&format!("\n{line}")),
            "no `{line}` in\n{text}"
        );
    }
    assert!(!text.contains("\nheightmap") && !text.contains("\ncontinent"));
    assert_eq!(read(&text).unwrap(), default);
    // A blank file is the default world too.
    assert_eq!(read("").unwrap(), default);
    assert_eq!(read("\n# nothing\n\n").unwrap(), default);
}

#[test]
fn every_value_of_every_key_prints_and_reads_back_bit_for_bit() {
    let mut rng = Lcg(0x5eed_1234_abcd_0001);
    for key in &PLANET_KEYS {
        for _ in 0..3000 {
            // A value as an option or a file sets it: the key's units times
            // the scale.
            let v = key.min + (key.max - key.min) * rng.unit();
            let mut planet = PlanetParams::earth();
            key.set(&mut planet, v);
            let si = key.si(&planet);
            let text = key.text(si);
            let back: f64 = text.parse().unwrap();
            assert_eq!(
                (back * key.scale).to_bits(),
                si.to_bits(),
                "{} {v}: printed {text}",
                key.name
            );
            // A value typed with a few digits prints as it was typed.
            let n = (key.min * 1000.0) as u64 + rng.next() % ((key.max - key.min) * 1000.0) as u64;
            let typed: f64 = format!("{}.{:03}", n / 1000, n % 1000).parse().unwrap();
            assert_eq!(
                key.text(typed * key.scale),
                format!("{typed}"),
                "{}",
                key.name
            );
        }
    }
    // Whole files: every key at once.
    for _ in 0..200 {
        let mut settings = WorldSettings::default();
        for key in &PLANET_KEYS {
            key.set(
                &mut settings.planet,
                key.min + (key.max - key.min) * rng.unit(),
            );
        }
        let back = read(&settings.to_text()).unwrap();
        assert_eq!(bits(&back.planet), bits(&settings.planet));
    }
}

#[test]
fn every_limit_round_trips_and_matches_the_planets_clamping() {
    for key in PLANET_KEYS.iter().filter(|k| !k.wraps) {
        for (inside, outside) in [
            (key.min, key.min - (key.max - key.min)),
            (key.max, key.max + (key.max - key.min)),
        ] {
            let mut planet = PlanetParams::earth();
            key.set(&mut planet, inside);
            let si = key.si(&planet);
            let back: f64 = key.text(si).parse().unwrap();
            assert_eq!((back * key.scale).to_bits(), si.to_bits(), "{}", key.name);
            assert_eq!(key.text(si), format!("{inside}"), "{}", key.name);
            // The limit is the planet's: inside it nothing is clamped,
            // outside it the value is clamped to it exactly.
            let (_, adjustments) = WorldSettings {
                planet,
                ..WorldSettings::default()
            }
            .validated();
            assert!(
                !adjustments
                    .iter()
                    .any(|a| matches!(a, Adjustment::Clamped { .. })),
                "{} {inside}: {adjustments:?}",
                key.name
            );
            let mut planet = PlanetParams::earth();
            key.set(&mut planet, outside);
            let (validated, adjustments) = WorldSettings {
                planet,
                ..WorldSettings::default()
            }
            .validated();
            assert_eq!(key.si(&validated.planet).to_bits(), si.to_bits());
            assert!(
                adjustments
                    .iter()
                    .any(|a| matches!(a, Adjustment::Clamped { parameter, .. } if *parameter == key.field)),
                "{} {outside}: {adjustments:?}",
                key.name
            );
            let back = read(&validated.to_text()).unwrap();
            assert_eq!(bits(&back.planet), bits(&validated.planet));
        }
    }
    // Perihelion wraps instead.
    let key = world_file::planet_key("perihelion").unwrap();
    for (given, used) in [(-30.0, 330.0), (360.0, 0.0), (725.5, 5.5), (0.0, 0.0)] {
        let mut planet = PlanetParams::earth();
        key.set(&mut planet, given);
        let (validated, _) = WorldSettings {
            planet,
            ..WorldSettings::default()
        }
        .validated();
        assert_eq!(validated.planet.perihelion_longitude_deg, used);
        assert_eq!(read(&validated.to_text()).unwrap(), validated);
    }
}

#[test]
fn adjustments_are_described_in_the_keys_units() {
    let mut planet = PlanetParams::earth();
    planet.solar_day = 3600.0;
    planet.surface_pressure = f64::NAN;
    planet.perihelion_longitude_deg = -30.0;
    let (_, adjustments) = WorldSettings {
        planet,
        ..WorldSettings::default()
    }
    .validated();
    let described: Vec<String> = adjustments.iter().map(describe_adjustment).collect();
    assert_eq!(
        described,
        [
            "solar-day 1 h is outside 4–240 h; using 4",
            "perihelion -30° wrapped to 330°",
            "surface-pressure was not a finite number; using Earth's 1.01325 bar",
        ]
    );
}

#[test]
fn errors_name_their_line() {
    let (line, message) = line_error("co2 = 400\n\nradius = 3000\nsealevel = 2\n");
    assert_eq!(line, 4);
    assert!(message.contains("unknown key `sealevel`"), "{message}");
    for key in world_file::keys() {
        assert!(message.contains(key), "{message} lists no {key}");
    }
    let (line, message) = line_error("co2 = 400\n# a comment\nco2 = 500\n");
    assert_eq!(line, 3);
    assert!(
        message.contains("twice") && message.contains("line 1"),
        "{message}"
    );
    let (line, message) = line_error("co2 = 400\nradius 3000\n");
    assert_eq!(line, 2);
    assert!(message.contains("NAME = VALUE"), "{message}");
    assert_eq!(line_error("co2 =\n").0, 1);
    assert_eq!(line_error("= 3\n").0, 1);
    let (line, message) = line_error("\nradius = big\n");
    assert_eq!(line, 2);
    assert!(message.contains("not a number"), "{message}");
    assert_eq!(line_error("continent = yes\n").0, 1);
    assert_eq!(line_error("heightmap-range = 5,1\n").0, 1);
    assert_eq!(line_error("heightmap-range = 5\n").0, 1);
    let (line, message) = line_error("continent = true\nco2 = 1\nheightmap = a.tif\n");
    assert_eq!(line, 3);
    assert!(
        message.contains("line 3") && message.contains("line 1"),
        "{message}"
    );
    assert_eq!(line_error("heightmap = a.tif\ncontinent = true\n").0, 2);
    // Not errors: `continent = false` beside a heightmap, a range without a
    // heightmap (unused), and numbers out of range or not finite, which the
    // planet's validation handles.
    let s = read("heightmap = a.tif\ncontinent = false\n").unwrap();
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: Path::new("base").join("a.tif"),
            png_range: None
        }
    );
    assert_eq!(
        read("heightmap-range = 0,1\n").unwrap().terrain,
        Terrain::BlankOcean
    );
    assert_eq!(
        read("heightmap-range = 0,1\ncontinent = true\n")
            .unwrap()
            .terrain,
        Terrain::Continent
    );
    let s = read("radius = 1e9\nco2 = inf\nsolar-day = NaN\n").unwrap();
    assert_eq!(s.planet.radius, 1e12);
    assert_eq!(s.planet.co2_ppm, f64::INFINITY);
    assert!(s.planet.solar_day.is_nan());
    // A missing file says which.
    let missing = std::env::temp_dir().join("fms-sim-no-such.world");
    let e = world_file::read(&missing).unwrap_err();
    assert!(matches!(e, WorldFileError::Io(..)));
    assert!(e.to_string().contains("fms-sim-no-such.world"));
}

#[test]
fn comments_blank_lines_and_paths() {
    let text = "# A world\n\n   # indented comment\nco2 = 280   # pre-industrial\n\
                \tradius=3390\t# Mars-sized\nheightmap = my maps/terrain #2.tif # with a space\n\
                heightmap-range = -100 , 2000\n";
    let s = read(text).unwrap();
    assert_eq!(s.planet.co2_ppm, 280.0);
    assert_eq!(s.planet.radius, 3390.0 * 1e3);
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: Path::new("base").join("my maps/terrain"),
            png_range: Some((-100.0, 2000.0))
        }
    );
    let s = read("heightmap = maps/#2.tif\n").unwrap();
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: Path::new("base").join("maps/#2.tif"),
            png_range: None
        }
    );
    // A relative path is relative to the file's directory; an absolute one
    // is left alone.
    let s = parse(
        "heightmap = ../data/earth.tif",
        "w",
        Path::new("worlds/mine"),
    )
    .unwrap();
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: PathBuf::from("worlds/mine/../data/earth.tif"),
            png_range: None
        }
    );
    let absolute = std::env::temp_dir().join("earth.tif");
    let s = parse(
        &format!("heightmap = {}", absolute.display()),
        "w",
        Path::new("worlds"),
    )
    .unwrap();
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: absolute.clone(),
            png_range: None
        }
    );
    // `read` takes the base from the file's own path.
    let dir = std::env::temp_dir().join(format!("fms-sim-world-file-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("relative.world");
    std::fs::write(&file, "heightmap = sub dir/h.png\n").unwrap();
    assert_eq!(
        world_file::read(&file).unwrap().terrain,
        Terrain::Heightmap {
            path: dir.join("sub dir/h.png"),
            png_range: None
        }
    );
    std::fs::remove_dir_all(&dir).unwrap();
    // A printed heightmap reads back, once absolute.
    let settings = WorldSettings {
        terrain: Terrain::Heightmap {
            path: PathBuf::from("rel/h.png"),
            png_range: Some((-1000.0, 1000.0)),
        },
        ..WorldSettings::default()
    }
    .with_absolute_paths()
    .unwrap();
    let back = parse(&settings.to_text(), "w", Path::new("elsewhere")).unwrap();
    assert_eq!(back, settings);
    let continent = WorldSettings {
        terrain: Terrain::Continent,
        ..WorldSettings::default()
    };
    assert_eq!(read(&continent.to_text()).unwrap(), continent);
}

#[test]
fn a_one_line_file_changes_only_its_key() {
    let earth = PlanetParams::earth();
    for key in &PLANET_KEYS {
        let s = read(&format!("{} = 2.5\n", key.name)).unwrap();
        assert_eq!(s.terrain, Terrain::BlankOcean);
        let mut expected = earth;
        key.set(&mut expected, 2.5);
        assert_eq!(s.planet, expected, "{}", key.name);
        assert_ne!(s.planet, earth, "{}", key.name);
    }
    let s = read("continent = true").unwrap();
    assert_eq!((s.terrain, s.planet), (Terrain::Continent, earth));
    let s = read("heightmap = h.tif").unwrap();
    assert_eq!(s.planet, earth);
}

#[test]
fn command_line_terrain_replaces_the_files() {
    let file = || WorldSettings {
        terrain: Terrain::Heightmap {
            path: PathBuf::from("file.png"),
            png_range: Some((0.0, 1.0)),
        },
        ..WorldSettings::default()
    };
    let mut s = file();
    s.override_terrain(None, None, true);
    assert_eq!(s.terrain, Terrain::Continent);
    let mut s = file();
    s.override_terrain(Some(PathBuf::from("cli.tif")), None, false);
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: PathBuf::from("cli.tif"),
            png_range: None
        }
    );
    let mut s = file();
    s.override_terrain(None, Some((-5.0, 5.0)), false);
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: PathBuf::from("file.png"),
            png_range: Some((-5.0, 5.0))
        }
    );
    let mut s = file();
    s.override_terrain(None, None, false);
    assert_eq!(s, file());
    let mut s = WorldSettings {
        terrain: Terrain::Continent,
        ..WorldSettings::default()
    };
    s.override_terrain(Some(PathBuf::from("cli.tif")), None, false);
    assert!(matches!(s.terrain, Terrain::Heightmap { .. }));
    let mut s = WorldSettings::default();
    s.override_terrain(None, Some((-5.0, 5.0)), false);
    assert_eq!(s.terrain, Terrain::BlankOcean);
}

#[test]
fn the_committed_earth_world_is_earth_on_etopo() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../worlds/earth.world");
    let s = world_file::read(&path).unwrap();
    assert_eq!(s.planet, PlanetParams::earth());
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: path
                .parent()
                .unwrap()
                .join("../data/ETOPO_2022_v1_60s_N90W180_surface.tif"),
            png_range: None
        }
    );
}

const GRID: GridOptions = GridOptions {
    terrain_frequency: 20,
    climate_frequency: 8,
    steps_per_day: 48,
};

fn by_hand(planet: PlanetParams) -> World {
    World::new(WorldConfig {
        terrain_frequency: GRID.terrain_frequency,
        climate_frequency: GRID.climate_frequency,
        steps_per_day: GRID.steps_per_day,
        planet,
    })
}

/// The terrain fields and the validated planet, as bits.
fn terrain_bits(world: &World) -> (Vec<Vec<u64>>, Vec<u64>) {
    let t = world.core.terrain;
    let fields = [
        t.elevation,
        t.slope,
        t.sea,
        t.land_fraction,
        t.surface_height,
        t.surface_height_stddev,
        t.mean_slope,
    ]
    .into_iter()
    .map(|id| world.fields.read(id).iter().map(|v| v.to_bits()).collect())
    .collect();
    (fields, bits(world.planet.params()))
}

#[test]
fn building_from_settings_is_building_by_hand() {
    let settings = read("continent = true\nradius = 3390\nsolar-day = 30\n").unwrap();
    let (built, import) = settings.build(GRID).unwrap();
    assert!(import.is_none());
    let mut hand = by_hand(settings.planet);
    hand.set_idealized_continent();
    assert_eq!(terrain_bits(&built), terrain_bits(&hand));
    assert!(
        built
            .fields
            .read(built.core.terrain.land_fraction)
            .iter()
            .any(|&f| f > 0.0)
    );

    let (blank, _) = WorldSettings::default().build(GRID).unwrap();
    assert_eq!(
        terrain_bits(&blank),
        terrain_bits(&by_hand(PlanetParams::earth()))
    );

    // A synthetic PNG heightmap: a band of land with a ramp across it.
    use std::io::BufWriter;
    let dir = std::env::temp_dir().join(format!("fms-sim-world-build-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let png = dir.join("ramp.png");
    let (w, h) = (64u32, 32u32);
    let bytes: Vec<u8> = (0..w * h)
        .map(|i| {
            if (i / w) % 8 < 3 {
                0
            } else {
                (i % w * 4) as u8
            }
        })
        .collect();
    let mut enc = png::Encoder::new(BufWriter::new(std::fs::File::create(&png).unwrap()), w, h);
    enc.set_color(png::ColorType::Grayscale);
    enc.set_depth(png::BitDepth::Eight);
    enc.write_header()
        .unwrap()
        .write_image_data(&bytes)
        .unwrap();
    let file = dir.join("ramp.world");
    std::fs::write(
        &file,
        "heightmap = ramp.png\nheightmap-range = -2000,3000\n",
    )
    .unwrap();
    let settings = world_file::read(&file).unwrap();
    let (built, import) = settings.build(GRID).unwrap();
    assert_eq!(import.unwrap().size, (64, 32));
    let mut hand = by_hand(PlanetParams::earth());
    hand.load_heightmap(&png, Some((-2000.0, 3000.0))).unwrap();
    assert_eq!(terrain_bits(&built), terrain_bits(&hand));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_sea_prints_one_key_for_every_terrain_and_reads_back() {
    let terrains = [
        Terrain::BlankOcean,
        Terrain::Continent,
        Terrain::Heightmap {
            path: std::env::temp_dir().join("h.png"),
            png_range: Some((-100.0, 900.0)),
        },
    ];
    for terrain in terrains {
        let default = WorldSettings {
            terrain: terrain.clone(),
            ..WorldSettings::default()
        };
        let mut given = default.clone();
        given.set_sea_level(-123.456).unwrap();
        let mut placed = default.clone();
        placed.set_ocean_fraction(0.37);
        for (s, line) in [
            (&default, "sea-level = 0 "),
            (&given, "sea-level = -123.456 "),
            (&placed, "ocean-fraction = 0.37 "),
        ] {
            let text = s.to_text();
            assert!(
                text.contains(&format!("\n{line}")),
                "no `{line}` in\n{text}"
            );
            assert_eq!(
                text.matches("\nsea-level = ").count()
                    + text.matches("\nocean-fraction = ").count(),
                1,
                "{text}"
            );
            // In the terrain section, before the planet's.
            assert!(text.find(line).unwrap() < text.find("# Planet").unwrap());
            assert_eq!(&read(&text).unwrap(), s);
        }
        assert_eq!(given.sea_level, fms_sim::SeaLevel::Given(-123.456));
        assert_eq!(given.planet, PlanetParams::earth());
        assert_eq!(placed.sea_level, fms_sim::SeaLevel::Placed);
        assert_eq!(placed.planet.ocean_fraction, 0.37);
    }
    // Every bit of a level and of a fraction reads back.
    let mut rng = Lcg(0x5eed_5ea1_e7e1_0002);
    for _ in 0..2000 {
        let mut s = WorldSettings::default();
        s.set_sea_level(20_000.0 * rng.unit() - 10_000.0).unwrap();
        assert_eq!(read(&s.to_text()).unwrap(), s);
        s.set_ocean_fraction(rng.unit());
        assert_eq!(read(&s.to_text()).unwrap(), s);
    }
}

#[test]
fn both_sea_keys_in_one_file_are_an_error_naming_the_line() {
    let (line, message) = line_error("sea-level = 3\nco2 = 1\nocean-fraction = 0.5\n");
    assert_eq!(line, 3);
    assert!(
        message.contains("line 1") && message.contains("line 3"),
        "{message}"
    );
    let (line, _) = line_error("ocean-fraction = 0.5\n\nsea-level = 3\n");
    assert_eq!(line, 3);
    assert_eq!(line_error("sea-level = 1\nsea-level = 2\n").0, 2);
    assert_eq!(line_error("ocean-fraction = half\n").0, 1);
}

#[test]
fn a_sea_level_that_is_not_a_finite_number_is_an_error() {
    for value in ["inf", "-inf", "NaN"] {
        let (line, message) = line_error(&format!("co2 = 300\nsea-level = {value}\n"));
        assert_eq!(line, 2);
        assert!(message.contains("finite"), "{message}");
    }
    let (line, message) = line_error("sea-level = deep\n");
    assert_eq!(line, 1);
    assert!(message.contains("not a number"), "{message}");
    let mut s = WorldSettings::default();
    assert!(s.set_sea_level(f64::NAN).is_err());
    assert!(s.override_sea(Some(f64::INFINITY), None).is_err());
    assert_eq!(s, WorldSettings::default());
}

#[test]
fn a_one_line_sea_file_changes_only_the_sea() {
    let s = read("ocean-fraction = 0.5\n").unwrap();
    let mut planet = PlanetParams::earth();
    planet.ocean_fraction = 0.5;
    assert_eq!(s.terrain, Terrain::BlankOcean);
    assert_eq!(s.sea_level, fms_sim::SeaLevel::Placed);
    assert_eq!(s.planet, planet);
    assert_eq!(s.planet_params(), planet);
    let s = read("sea-level = -40\n").unwrap();
    assert_eq!(
        (s.terrain, s.sea_level, s.planet),
        (
            Terrain::BlankOcean,
            fms_sim::SeaLevel::Given(-40.0),
            PlanetParams::earth()
        )
    );
}

#[test]
fn an_ocean_fraction_outside_0_1_is_clamped_and_described() {
    let s = read("ocean-fraction = 1.5\n").unwrap();
    let (validated, adjustments) = s.validated();
    assert_eq!(validated.planet.ocean_fraction, 1.0);
    assert_eq!(validated.sea_level, fms_sim::SeaLevel::Placed);
    let described: Vec<String> = adjustments.iter().map(describe_adjustment).collect();
    assert_eq!(described, ["ocean-fraction 1.5 is outside 0–1; using 1"]);
    assert!(validated.to_text().contains("\nocean-fraction = 1 "));
    let (validated, adjustments) = read("ocean-fraction = -0.2\n").unwrap().validated();
    assert_eq!(validated.planet.ocean_fraction, 0.0);
    assert_eq!(
        describe_adjustment(&adjustments[0]),
        "ocean-fraction -0.2 is outside 0–1; using 0"
    );
    let (_, adjustments) = read("ocean-fraction = NaN\n").unwrap().validated();
    assert_eq!(
        describe_adjustment(&adjustments[0]),
        "ocean-fraction was not a finite number; using Earth's 0.71"
    );
    // With a given level the ocean fraction is unused: Earth's, unprinted
    // and unvalidated, whatever the settings hold.
    let mut planet = PlanetParams::earth();
    planet.ocean_fraction = 7.0;
    let s = WorldSettings {
        planet,
        ..WorldSettings::default()
    };
    let (validated, adjustments) = s.validated();
    assert!(adjustments.is_empty(), "{adjustments:?}");
    assert_eq!(validated.planet, PlanetParams::earth());
    assert_eq!(s.planet_params(), PlanetParams::earth());
    assert!(!s.to_text().contains("\nocean-fraction ="));
}

#[test]
fn the_command_lines_sea_replaces_the_files() {
    let placed = read("continent = true\nocean-fraction = 0.4\n").unwrap();
    let given = read("continent = true\nsea-level = 25\n").unwrap();
    for file in [&placed, &given] {
        let mut s = file.clone();
        s.override_sea(None, None).unwrap();
        assert_eq!(&s, file);
        let mut s = file.clone();
        s.override_sea(Some(-10.0), None).unwrap();
        assert_eq!(s, read("continent = true\nsea-level = -10\n").unwrap());
        let mut s = file.clone();
        s.override_sea(None, Some(0.6)).unwrap();
        assert_eq!(s, read("continent = true\nocean-fraction = 0.6\n").unwrap());
        let mut s = file.clone();
        assert!(s.override_sea(Some(1.0), Some(0.5)).is_err());
    }
}

#[test]
fn the_north_pole_prints_for_a_heightmap_and_the_continent_and_reads_back() {
    use fms_sim::NorthPole;
    let terrains = [
        Terrain::Continent,
        Terrain::Heightmap {
            path: std::env::temp_dir().join("h.png"),
            png_range: Some((-100.0, 900.0)),
        },
    ];
    for terrain in terrains {
        for (lat, lon, printed) in [
            (90.0, 0.0, "90,0"),
            (90.0, 123.0, "90,123"),
            (0.0, 0.0, "0,0"),
            (-90.0, 0.0, "-90,0"),
            (37.5, -122.25, "37.5,-122.25"),
            (-0.0, -0.0, "0,0"),
            (12.0, 725.5, "12,725.5"),
        ] {
            let s = WorldSettings {
                terrain: terrain.clone(),
                north_pole: NorthPole::new(lat, lon).unwrap(),
                ..WorldSettings::default()
            };
            let text = s.to_text();
            let line = format!("\nnorth-pole = {printed} ");
            assert!(text.contains(&line), "no `{line}` in\n{text}");
            assert_eq!(text.matches("\nnorth-pole = ").count(), 1);
            // In the terrain section, before the sea's key and the planet's.
            let at = text.find(&line).unwrap();
            assert!(at < text.find("\nsea-level = ").unwrap());
            assert!(at < text.find("# Planet").unwrap());
            assert_eq!(read(&text).unwrap(), s);
        }
    }
    // Every bit of a pole reads back.
    let mut rng = Lcg(0x5eed_0e01_e000_0003);
    for _ in 0..2000 {
        let pole = NorthPole::new(180.0 * rng.unit() - 90.0, 1440.0 * rng.unit() - 720.0).unwrap();
        let s = WorldSettings {
            terrain: Terrain::Continent,
            north_pole: pole,
            ..WorldSettings::default()
        };
        let back = read(&s.to_text()).unwrap();
        assert_eq!(back.north_pole.lat().to_bits(), pole.lat().to_bits());
        assert_eq!(back.north_pole.lon().to_bits(), pole.lon().to_bits());
    }
    // A blank ocean's pole is unused and not printed.
    let s = WorldSettings {
        north_pole: NorthPole::new(0.0, 0.0).unwrap(),
        ..WorldSettings::default()
    };
    assert!(!s.to_text().contains("north-pole"));
    assert_eq!(s.turn(), None);
}

#[test]
fn a_north_pole_out_of_range_or_not_lat_lon_is_an_error_naming_the_line() {
    for value in [
        "91,0", "-90.5,0", "nan,0", "0,NaN", "inf,0", "0,-inf", "10", "a,b", "1,b", "",
    ] {
        let text = format!("continent = true\nco2 = 300\nnorth-pole = {value}\n");
        let (line, message) = line_error(&text);
        assert_eq!(line, 3, "{value}");
        assert!(
            message.contains("north-pole") || message.contains("NAME = VALUE"),
            "{value}: {message}"
        );
    }
    let (_, message) = line_error("north-pole = 91,0\n");
    assert!(
        message.contains("latitude") && message.contains("91"),
        "{message}"
    );
    let (_, message) = line_error("north-pole = 10\n");
    assert!(message.contains("LAT,LON"), "{message}");
    let (_, message) = line_error("north-pole = a,b\n");
    assert!(message.contains("not a number"), "{message}");
    assert_eq!(line_error("north-pole = 0,0\nnorth-pole = 1,1\n").0, 2);
    // Whitespace round either number is allowed, and the limits are in.
    for (value, lat, lon) in [(" 90 , -180 ", 90.0, -180.0), ("-90,1e3", -90.0, 1000.0)] {
        let s = read(&format!("continent = true\nnorth-pole = {value}\n")).unwrap();
        assert_eq!((s.north_pole.lat(), s.north_pole.lon()), (lat, lon));
    }
}

#[test]
fn a_one_line_north_pole_file_changes_only_the_turn() {
    use fms_sim::NorthPole;
    let s = read("north-pole = 0,0\n").unwrap();
    assert_eq!(
        s,
        WorldSettings {
            north_pole: NorthPole::new(0.0, 0.0).unwrap(),
            ..WorldSettings::default()
        }
    );
    assert_ne!(s, WorldSettings::default());
    assert_eq!(s.planet, PlanetParams::earth());
    assert_eq!(s.terrain, Terrain::BlankOcean);
    assert_eq!(s.sea_level, fms_sim::SeaLevel::default());
    // On a blank ocean it is no turn: the world is the default one.
    let (turned, _) = s.build(GRID).unwrap();
    let (default, _) = WorldSettings::default().build(GRID).unwrap();
    assert_eq!(terrain_bits(&turned), terrain_bits(&default));
    // The default is 90,0.
    assert_eq!(WorldSettings::default().north_pole.lat(), 90.0);
    assert_eq!(WorldSettings::default().north_pole.lon(), 0.0);
    assert!(!WorldSettings::default().north_pole.is_turned());
}

#[test]
fn a_replaced_terrain_keeps_the_files_north_pole() {
    use fms_sim::NorthPole;
    let file = read("heightmap = file.png\nnorth-pole = 0,0\n").unwrap();
    let mut s = file.clone();
    s.override_terrain(None, None, true);
    assert_eq!(s.terrain, Terrain::Continent);
    assert_eq!(s.north_pole, NorthPole::new(0.0, 0.0).unwrap());
    assert!(s.turn().is_some());
    let mut s = read("continent = true\nnorth-pole = 37,-122\n").unwrap();
    s.override_terrain(Some(PathBuf::from("cli.tif")), None, false);
    assert_eq!(s.north_pole, NorthPole::new(37.0, -122.0).unwrap());
}

#[test]
fn the_committed_turned_earth_is_earth_on_etopo_turned() {
    use fms_sim::NorthPole;
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../worlds");
    let earth = world_file::read(&dir.join("earth.world")).unwrap();
    assert_eq!(earth.north_pole, NorthPole::default());
    let turned = world_file::read(&dir.join("turned-earth.world")).unwrap();
    assert_eq!(turned.planet, PlanetParams::earth());
    assert_eq!(turned.sea_level, fms_sim::SeaLevel::Given(0.0));
    assert_eq!(
        turned.terrain,
        Terrain::Heightmap {
            path: dir.join("../data/ETOPO_2022_v1_60s_N90W180_surface.tif"),
            png_range: None
        }
    );
    assert_eq!(turned.north_pole, NorthPole::new(0.0, 0.0).unwrap());
    assert_eq!(
        turned,
        WorldSettings {
            north_pole: NorthPole::new(0.0, 0.0).unwrap(),
            ..earth
        }
    );
}

#[test]
fn the_committed_larger_planet_is_the_turned_earth_on_a_larger_planet_of_a_dimmer_star() {
    use fms_sim::NorthPole;
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../worlds");
    let turned = world_file::read(&dir.join("turned-earth.world")).unwrap();
    let larger = world_file::read(&dir.join("larger-planet.world")).unwrap();
    assert_eq!(
        larger.planet,
        PlanetParams {
            radius: 8.0e6,
            gravity: 14.5,
            year_days: 207.0,
            luminosity: 0.4,
            semi_major_axis_au: 0.63,
            ..PlanetParams::earth()
        }
    );
    assert_eq!(larger.sea_level, fms_sim::SeaLevel::Given(0.0));
    assert_eq!(
        larger.terrain,
        Terrain::Heightmap {
            path: dir.join("../data/ETOPO_2022_v1_60s_N90W180_surface.tif"),
            png_range: None
        }
    );
    assert_eq!(larger.north_pole, NorthPole::new(0.0, 0.0).unwrap());
    assert_eq!(
        larger,
        WorldSettings {
            planet: larger.planet,
            ..turned
        }
    );
}

#[test]
fn a_bedrock_reads_relative_to_the_file_prints_and_reads_back() {
    let text = "heightmap = maps/h.png\nheightmap-range = -50,77.5\nbedrock = maps/ice/b.png\n";
    let s = read(text).unwrap();
    assert_eq!(s.bedrock, Some(Path::new("base").join("maps/ice/b.png")));
    assert_eq!(
        s.terrain,
        Terrain::Heightmap {
            path: Path::new("base").join("maps/h.png"),
            png_range: Some((-50.0, 77.5))
        }
    );
    // In a file, relative to its directory, as the heightmap is; the key's
    // place among the terrain's does not matter.
    let dir = std::env::temp_dir().join(format!("fms-sim-bedrock-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("ice.world");
    std::fs::write(&file, "bedrock = b.tif\nco2 = 280\nheightmap = h.tif\n").unwrap();
    let from_file = world_file::read(&file).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(from_file.bedrock, Some(dir.join("b.tif")));
    assert_eq!(from_file.planet.co2_ppm, 280.0);
    // Printed with the terrain, after the heightmap's keys and before the
    // turn, the sea and the planet, and read back to the same settings.
    let printed = s.to_text();
    let line = "\nbedrock = base/maps/ice/b.png ";
    assert!(printed.contains(line), "no `{line}` in\n{printed}");
    assert_eq!(printed.matches("\nbedrock = ").count(), 1);
    let at = printed.find(line).unwrap();
    assert!(at > printed.find("\nheightmap-range = ").unwrap());
    assert!(at < printed.find("\nnorth-pole = ").unwrap());
    assert!(at < printed.find("\nsea-level = ").unwrap());
    assert_eq!(parse(&printed, "printed", Path::new("")).unwrap(), s);
    // `fms-climate world` prints it absolute, as the heightmap.
    let (resolved, _) = s.resolved_text().unwrap();
    let absolute = std::path::absolute(Path::new("base").join("maps/ice/b.png")).unwrap();
    assert!(
        resolved.contains(&format!("\nbedrock = {} ", absolute.display())),
        "{resolved}"
    );
    let back = parse(&resolved, "resolved", Path::new("")).unwrap();
    assert_eq!(back.bedrock, Some(absolute));
    // Given twice, an error naming the line.
    let (line, message) = line_error("heightmap = h.tif\nbedrock = a.tif\nbedrock = b.tif\n");
    assert_eq!(line, 3);
    assert!(message.contains("line 2"), "{message}");
}

#[test]
fn a_world_without_a_bedrock_prints_none() {
    let terrains = [
        Terrain::BlankOcean,
        Terrain::Continent,
        Terrain::Heightmap {
            path: PathBuf::from("h.png"),
            png_range: Some((0.0, 1.0)),
        },
    ];
    for terrain in terrains {
        let s = WorldSettings {
            terrain,
            ..WorldSettings::default()
        };
        assert_eq!(s.bedrock, None);
        let text = s.to_text();
        assert!(!text.contains("bedrock"), "{text}");
        assert_eq!(parse(&text, "printed", Path::new("")).unwrap(), s);
    }
    // Nor do the committed worlds have one.
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../worlds");
    for name in ["earth.world", "turned-earth.world", "larger-planet.world"] {
        assert_eq!(world_file::read(&dir.join(name)).unwrap().bedrock, None);
    }
}

#[test]
fn a_bedrock_needs_a_heightmap_terrain() {
    for (text, line, terrain) in [
        ("bedrock = b.tif\n", 1, "a blank ocean"),
        ("co2 = 280\nbedrock = b.tif\n", 2, "a blank ocean"),
        (
            "continent = true\nbedrock = b.tif\n",
            2,
            "the idealized continent",
        ),
        (
            "bedrock = b.tif\ncontinent = true\n",
            1,
            "the idealized continent",
        ),
    ] {
        let (at, message) = line_error(text);
        assert_eq!(at, line, "{text:?}");
        assert!(
            message.starts_with("`bedrock` needs a heightmap terrain") && message.contains(terrain),
            "{text:?}: {message}"
        );
    }
    // A bedrock with a heightmap, and `continent = false`, is fine.
    let s = read("bedrock = b.tif\ncontinent = false\nheightmap = h.tif\n").unwrap();
    assert_eq!(s.bedrock, Some(Path::new("base").join("b.tif")));
}

#[test]
fn command_line_terrain_and_bedrock_replace_the_files() {
    let file =
        || read("heightmap = file.png\nheightmap-range = 0,1\nbedrock = under.png\n").unwrap();
    let files = Some(Path::new("base").join("under.png"));
    assert_eq!(file().bedrock, files);
    // A terrain replaced whole drops the file's bedrock.
    let mut s = file();
    s.override_terrain(None, None, true);
    assert_eq!(
        (s.terrain.clone(), s.bedrock.clone()),
        (Terrain::Continent, None)
    );
    let mut s = file();
    s.override_terrain(Some(PathBuf::from("cli.tif")), None, false);
    assert_eq!(s.bedrock, None);
    // A range alone, or nothing, keeps it.
    let mut s = file();
    s.override_terrain(None, Some((-5.0, 5.0)), false);
    assert_eq!(s.bedrock, files);
    let mut s = file();
    s.override_terrain(None, None, false);
    s.override_bedrock(None).unwrap();
    assert_eq!(s, file());
    // --bedrock replaces the file's, and with --heightmap is kept.
    let mut s = file();
    s.override_bedrock(Some(PathBuf::from("cli-under.tif")))
        .unwrap();
    assert_eq!(s.bedrock, Some(PathBuf::from("cli-under.tif")));
    let mut s = file();
    s.override_terrain(Some(PathBuf::from("cli.tif")), None, false);
    s.override_bedrock(Some(PathBuf::from("cli-under.tif")))
        .unwrap();
    assert_eq!(s.bedrock, Some(PathBuf::from("cli-under.tif")));
    // With the continent or a blank ocean, an error that begins with the
    // key's name and leaves the settings.
    for (terrain, words) in [
        (Terrain::Continent, "the idealized continent"),
        (Terrain::BlankOcean, "a blank ocean"),
    ] {
        let mut s = WorldSettings {
            terrain,
            ..WorldSettings::default()
        };
        let before = s.clone();
        let e = s
            .override_bedrock(Some(PathBuf::from("b.tif")))
            .unwrap_err();
        assert!(
            e.starts_with("bedrock needs a heightmap terrain") && e.contains(words),
            "{e}"
        );
        assert_eq!(s, before);
    }
    let mut s = file();
    s.override_terrain(None, None, true);
    assert!(s.override_bedrock(Some(PathBuf::from("b.tif"))).is_err());
}

#[test]
fn a_world_without_a_bedrock_reads_none() {
    // Nothing is read: the settings' land ice is `None` on any terrain.
    for text in ["", "continent = true\n"] {
        let s = read(text).unwrap();
        let (world, _) = s.build(GRID).unwrap();
        assert!(s.land_ice(&world).unwrap().is_none());
    }
}
