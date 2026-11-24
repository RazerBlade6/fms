//! `fms-climate run --params FILE` and `--set NAME=VALUE`: physics
//! parameters changed for one run by name ([`fms_atmos::settable`]).

use std::fmt::Write as _;
use std::path::Path;

use fms_atmos::settable::{self, Assignment, Override};

/// The assignments of the parameter file at `file`, if any, then of each
/// `--set` in `sets`, in the order they apply.
pub fn read(file: Option<&Path>, sets: &[String]) -> Result<Vec<Assignment>, String> {
    let mut out = Vec::new();
    if let Some(path) = file {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("--params: cannot read {}: {e}", path.display()))?;
        out.extend(settable::parse_file(&text, &path.display().to_string())?);
    }
    for set in sets {
        out.push(settable::parse_assignment(set, "--set")?);
    }
    Ok(out)
}

/// One line per parameter set, for the run's description:
/// `parameter override: name = value (default d)`. Empty without any.
pub fn describe(overrides: &[Override]) -> String {
    let mut text = String::new();
    for o in overrides {
        let _ = write!(
            text,
            "\nparameter override: {} = {} (default {})",
            o.name, o.value, o.default
        );
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_atmos::PhysicsParams;

    #[test]
    fn the_file_comes_before_the_sets_and_each_line_names_its_default() {
        let dir = std::env::temp_dir().join(format!("fms-overrides-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("tuned.txt");
        std::fs::write(&path, "# tuned\nco2 = 280\nland.albedo = 0.25\n").unwrap();
        let assignments = read(Some(&path), &["co2=560".into()]).unwrap();
        let mut params = PhysicsParams::default();
        let done = settable::apply(&mut params, &assignments).unwrap();
        assert_eq!(params.co2, 560.0);
        assert_eq!(
            describe(&done),
            "\nparameter override: co2 = 560.0 (default 420.0)\
             \nparameter override: land.albedo = 0.25 (default 0.2395)"
        );
        assert!(read(Some(&dir.join("missing.txt")), &[]).is_err());
        assert!(
            read(None, &["co2".into()])
                .unwrap_err()
                .contains("NAME = VALUE")
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
