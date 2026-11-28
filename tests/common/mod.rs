//! Helpers and fixtures shared by the integration tests, as `conftest.py` is in the
//! Python package.
//!
//! Each test file compiles this module separately and uses only part of it.
#![allow(dead_code)]

use std::path::PathBuf;

/// Return the path of a file in `tests/data`.
pub fn locate_data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

/// The titles of the records in `drugs-3d.sdf`, in file order.
pub const DRUG_NAMES: [&str; 6] = [
    "aspirin",
    "caffeine",
    "ibuprofen",
    "paracetamol",
    "nicotine",
    "diazepam",
];

/// An SD record the toolkit refuses: carbon with five bonds fails sanitising.
pub const UNREADABLE_RECORD: &str = "broken
  hand-written

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.8000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
   -1.8000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.8000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.8000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    1.8000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  0
  1  6  1  0
M  END
";

/// Write `drugs-3d.sdf` with [`UNREADABLE_RECORD`] second into `dir`, and return its
/// path.
pub fn write_sdf_with_a_bad_record(dir: &std::path::Path) -> PathBuf {
    let text = std::fs::read_to_string(locate_data("drugs-3d.sdf")).unwrap();
    let mut records: Vec<&str> = text.split("$$$$\n").collect();
    records.insert(1, UNREADABLE_RECORD);
    let path = dir.join("with-bad-record.sdf");
    std::fs::write(&path, records.join("$$$$\n")).unwrap();
    path
}

/// Write `drugs-3d.sdf` gzipped and cut in the middle of the stream into `dir`, and
/// return its path.
pub fn write_truncated_gzip(dir: &std::path::Path) -> PathBuf {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    let text = std::fs::read(locate_data("drugs-3d.sdf")).unwrap();
    std::io::Write::write_all(&mut encoder, &text).unwrap();
    let bytes = encoder.finish().unwrap();
    let path = dir.join("truncated.sdf.gz");
    std::fs::write(&path, &bytes[..bytes.len() / 2]).unwrap();
    path
}

/// Assert that `actual` and `expected` agree element by element to within
/// `abs + rel * |expected|`, as `numpy.testing.assert_allclose` does. NaN equals NaN.
#[track_caller]
pub fn assert_close(actual: &[f64], expected: &[f64], rel: f64, abs: f64) {
    assert_eq!(
        actual.len(),
        expected.len(),
        "lengths differ: {actual:?} and {expected:?}"
    );
    for (index, (a, e)) in actual.iter().zip(expected).enumerate() {
        let agree = (a.is_nan() && e.is_nan()) || (a - e).abs() <= abs + rel * e.abs();
        assert!(
            agree,
            "element {index}: {a} differs from {e} by more than rel {rel}, abs {abs}\n\
             actual:   {actual:?}\nexpected: {expected:?}"
        );
    }
}

/// A logger that keeps the warnings of each thread for that thread alone, so tests
/// that run in parallel see only their own.
struct ThreadLogger;

thread_local! {
    static WARNINGS: std::cell::RefCell<Option<Vec<String>>> =
        const { std::cell::RefCell::new(None) };
}

impl log::Log for ThreadLogger {
    fn enabled(&self, metadata: &log::Metadata<'_>) -> bool {
        metadata.level() <= log::Level::Warn
    }

    fn log(&self, record: &log::Record<'_>) {
        if self.enabled(record.metadata()) {
            WARNINGS.with_borrow_mut(|warnings| {
                if let Some(warnings) = warnings {
                    warnings.push(record.args().to_string());
                }
            });
        }
    }

    fn flush(&self) {}
}

/// Run `body` and return its result with the warnings it logged, as `caplog_loguru`
/// collects them in the Python tests.
pub fn capture_warnings<T>(body: impl FnOnce() -> T) -> (T, Vec<String>) {
    static INSTALL: std::sync::Once = std::sync::Once::new();
    INSTALL.call_once(|| {
        log::set_logger(&ThreadLogger).expect("no other logger in the tests");
        log::set_max_level(log::LevelFilter::Warn);
    });
    WARNINGS.set(Some(Vec::new()));
    let result = body();
    let warnings = WARNINGS.take().unwrap_or_default();

    (result, warnings)
}

/// Return the text of a reference fixture in `tests/data/reference`, without the
/// comment line that names the versions that made it.
pub fn read_reference_text(name: &str) -> String {
    let text = std::fs::read_to_string(locate_data("reference").join(name)).unwrap();
    let mut kept = String::with_capacity(text.len());
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        kept.push_str(line);
        kept.push('\n');
    }
    kept
}

/// Return a moments fixture written by the Python package.
pub fn read_reference_table(name: &str) -> usr::moments::MomentTable {
    usr::io::read_moment_table(read_reference_text(name).as_bytes()).unwrap()
}

/// One row of a hits CSV: query, query conformer, title, conformer and score.
pub type HitRow = (String, usize, String, usize, f64);

/// Return the rows of a hits CSV.
pub fn parse_hits(text: &str) -> Vec<HitRow> {
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("Query,QueryConformer,Title,Conformer,Score")
    );
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split(',').collect();
            (
                fields[0].to_owned(),
                fields[1].parse().unwrap(),
                fields[2].to_owned(),
                fields[3].parse().unwrap(),
                fields[4].parse().unwrap(),
            )
        })
        .collect()
}

/// Return a hits fixture written by the Python package.
pub fn read_reference_hits(name: &str) -> Vec<HitRow> {
    parse_hits(&read_reference_text(name))
}
