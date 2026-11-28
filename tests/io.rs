//! Tests for reading and writing moments and hits as CSV, and for reading SD files.
//!
//! Ports `tests/unit/test_io.py`. Not ported: the `-12` case of
//! `test_a_moment_header_of_another_number_is_refused`, since the number of moments
//! is a `usize`. The messages that quote Python's `int()` and `float()` errors quote
//! Rust's parse errors instead.

mod common;

use common::{read_reference_table, read_reference_text};
use rstest::rstest;
use usr::io::{make_moment_header, read_moment_table, write_hits, write_moment_table};
use usr::moments::MomentTable;
use usr::search::Hit;

/// The header of a USR moments CSV.
const MOMENT_HEADER: &str = "Title,Conformer,M1,M2,M3,M4,M5,M6,M7,M8,M9,M10,M11,M12";

/// The Python test round-trips the moments of three embedded aspirin conformers; here
/// the moments of the 3D drugs, as the Python package wrote them, and a row of odd
/// values.
#[rstest]
#[case::usr("usr.csv")]
#[case::usrcat("usrcat.csv")]
fn a_moment_table_survives_a_round_trip_exactly(#[case] fixture: &str) {
    let table = read_reference_table(fixture);
    let width = table.width();
    let mut odd = MomentTable::new(width).unwrap();
    let mut moments = vec![f64::NAN, -0.0, 1e-300];
    moments.extend((0..width - 3).map(|value| value as f64));
    odd.push_row("Title, with \"quotes\"", 7, &moments).unwrap();

    for original in [table, odd] {
        let mut csv = Vec::new();
        write_moment_table(&original, &mut csv).unwrap();

        let copy = read_moment_table(csv.as_slice()).unwrap();

        let text = String::from_utf8(csv).unwrap();
        assert_eq!(
            text.lines().next().unwrap(),
            make_moment_header(width).unwrap().join(",")
        );
        assert_eq!(copy.titles(), original.titles());
        assert_eq!(copy.conformers(), original.conformers());
        for (a, b) in copy.moments().iter().zip(original.moments()) {
            assert!(
                a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()),
                "{a} != {b}"
            );
        }
    }
}

/// New in the port: Rust writes the moments with the same digits as Python.
#[test]
fn a_moment_table_is_written_as_python_writes_it() {
    let expected = read_reference_text("usrcat.csv");
    let table = read_moment_table(expected.as_bytes()).unwrap();
    let mut csv = Vec::new();

    write_moment_table(&table, &mut csv).unwrap();

    assert_eq!(String::from_utf8(csv).unwrap(), expected);
}

#[test]
fn a_moment_table_is_written_with_its_header() {
    let table = read_reference_table("aspirin-usr.csv");
    let mut csv = Vec::new();

    write_moment_table(&table, &mut csv).unwrap();

    let text = String::from_utf8(csv).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], MOMENT_HEADER);
    assert!(lines[1].starts_with("aspirin,0,"));
    assert_eq!(lines.len(), 4);
}

#[test]
fn an_empty_moments_csv_reads_as_an_empty_table() {
    let table = read_moment_table(format!("{MOMENT_HEADER}\n").as_bytes()).unwrap();

    assert!(table.is_empty());
    assert_eq!(table.width(), 12);
}

const NOT_MOMENTS: &str = "not a moments CSV: the header must be Title,Conformer,M1,...,Mn for \
                           n a positive multiple of 12, not ";

#[rstest]
#[case::empty("", format!("{NOT_MOMENTS}empty"))]
#[case::hits("Title,Conformer,Score\n", format!("{NOT_MOMENTS}Title,Conformer,Score"))]
#[case::thirteen(
    "Title,Conformer,M1,M2,M3,M4,M5,M6,M7,M8,M9,M10,M11,M12,M13\n",
    format!("{NOT_MOMENTS}Title,Conformer,M1,M2,M3,M4,M5,M6,M7,M8,M9,M10,M11,M12,M13")
)]
#[case::out_of_order(
    "Title,Conformer,M2,M1,M3,M4,M5,M6,M7,M8,M9,M10,M11,M12\n",
    format!("{NOT_MOMENTS}Title,Conformer,M2,M1,M3,M4,M5,M6,M7,M8,M9,M10,M11,M12")
)]
#[case::short_row(
    "HEADER\nmol,0,1,2\n",
    "line 2 of the moments CSV has 4 fields, not 14".to_owned()
)]
#[case::crlf_row(
    "HEADER\r\nmol,0,1,2\r\n",
    "line 2 of the moments CSV has 4 fields, not 14".to_owned()
)]
#[case::crlf_row_after_a_blank_line(
    "HEADER\r\n\r\nmol,0,1,2\r\n",
    "line 3 of the moments CSV has 4 fields, not 14".to_owned()
)]
#[case::row_after_a_blank_line(
    "HEADER\n\nmol,0,1,2\n",
    "line 3 of the moments CSV has 4 fields, not 14".to_owned()
)]
#[case::short_usrcat_row(
    &format!("{}\nmol,0,{}\n", make_moment_header(24).unwrap().join(","), ["1"; 12].join(",")),
    "line 2 of the moments CSV has 14 fields, not 26".to_owned()
)]
#[case::conformer(
    "HEADER\nmol,first,1,2,3,4,5,6,7,8,9,10,11,12\n",
    "line 2 of the moments CSV is not a title, an integer conformer id and 12 numbers: \
     conformer id 'first' is not an integer: invalid digit found in string"
        .to_owned()
)]
#[case::moment(
    "HEADER\nmol,0,1,2,3,4,5,6,7,8,9,10,11,twelve\n",
    "line 2 of the moments CSV is not a title, an integer conformer id and 12 numbers: \
     moment 'twelve' is not a number: invalid float literal"
        .to_owned()
)]
fn a_malformed_moments_csv_is_refused(#[case] text: &str, #[case] message: String) {
    let text = text.replace("HEADER", MOMENT_HEADER);

    let error = read_moment_table(text.as_bytes()).unwrap_err();

    assert_eq!(error.to_string(), message);
}

#[test]
fn hits_are_written_in_order_with_their_header() {
    let hit = |title, conformer, score| Hit {
        query: "q",
        query_conformer: 0,
        title,
        conformer,
        score,
    };
    let mut csv = Vec::new();

    let count = write_hits([hit("a", 1, 1.0), hit("b", 0, 0.25)], &mut csv).unwrap();

    assert_eq!(count, 2);
    assert_eq!(
        String::from_utf8(csv).unwrap().lines().collect::<Vec<_>>(),
        [
            "Query,QueryConformer,Title,Conformer,Score",
            "q,0,a,1,1.0",
            "q,0,b,0,0.25"
        ]
    );
}

#[test]
fn the_moment_header_names_every_moment() {
    assert_eq!(make_moment_header(60).unwrap()[60..], ["M59", "M60"]);
    assert_eq!(make_moment_header(36).unwrap().len(), 38);
}

#[rstest]
#[case(0)]
#[case(11)]
#[case(13)]
fn a_moment_header_of_another_number_is_refused(#[case] num_moments: usize) {
    let error = make_moment_header(num_moments).unwrap_err();

    assert_eq!(
        error.to_string(),
        format!("a moments CSV holds a positive multiple of 12 moments, not {num_moments}")
    );
}

#[test]
fn an_empty_usrcat_csv_reads_as_an_empty_table_of_sixty_moments() {
    let header = make_moment_header(60).unwrap().join(",") + "\n";

    let table = read_moment_table(header.as_bytes()).unwrap();

    assert!(table.is_empty());
    assert_eq!(table.width(), 60);
}

/// Reading SD files, which needs the chemistry of the `cosmolkit` feature.
#[cfg(feature = "cosmolkit")]
mod sd_files {
    use std::path::Path;

    use rstest::rstest;
    use usr::cosmolkit::Molecule;
    use usr::molecule::{MomentOptions, get_usr_moment_table, read_molecules};

    use super::common::{DRUG_NAMES, capture_warnings, locate_data, write_sdf_with_a_bad_record};

    fn get_title(mol: &Molecule) -> String {
        String::from_utf8_lossy(mol.properties().name().unwrap().as_ref()).into_owned()
    }

    fn read_titles(path: &Path) -> Vec<String> {
        read_molecules(path, true)
            .unwrap()
            .map(|mol| get_title(&mol.unwrap()))
            .collect()
    }

    #[test]
    fn the_molecules_of_an_sd_file_are_read_in_order() {
        let mols: Vec<_> = read_molecules(locate_data("drugs-3d.sdf"), true)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();

        assert_eq!(
            mols.iter().map(get_title).collect::<Vec<_>>()[..2],
            ["aspirin", "caffeine"]
        );
        assert_eq!(mols.len(), 6);
        assert_eq!(mols[0].num_atoms(), 13);
    }

    #[test]
    fn hydrogen_atoms_are_kept_on_request() {
        let first = read_molecules(locate_data("drugs-3d.sdf"), false)
            .unwrap()
            .next()
            .unwrap()
            .unwrap();

        assert_eq!(first.num_atoms(), 21);
    }

    #[test]
    fn an_sd_file_name_is_matched_without_regard_to_case() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("DRUGS.SDF");
        std::fs::copy(locate_data("drugs-3d.sdf"), &path).unwrap();

        assert_eq!(read_titles(&path).len(), 6);
    }

    /// The Python test compares Mol blocks; with no Mol block writer needed here, the
    /// moments and titles stand in for them.
    #[test]
    fn a_gzipped_sd_file_reads_as_the_plain_one() {
        let dir = tempfile::tempdir().unwrap();
        let gzipped = dir.path().join("drugs.sdf.gz");
        let plain = locate_data("drugs-3d.sdf");
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        std::io::Write::write_all(&mut encoder, &std::fs::read(&plain).unwrap()).unwrap();
        std::fs::write(&gzipped, encoder.finish().unwrap()).unwrap();
        let read_table = |path: &Path| {
            let mols = read_molecules(path, true).unwrap();
            get_usr_moment_table(mols, &MomentOptions::default()).unwrap()
        };

        assert_eq!(read_table(&gzipped), read_table(&plain));
    }

    #[test]
    fn an_unreadable_record_is_skipped_with_a_warning() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_sdf_with_a_bad_record(dir.path());

        let (titles, warnings) = capture_warnings(|| read_titles(&path));

        assert_eq!(titles, DRUG_NAMES);
        assert_eq!(warnings.len(), 1);
        let prefix = format!(
            "skipped record 2 of {}: cosmolkit could not read it (",
            path.display()
        );
        assert!(warnings[0].starts_with(&prefix), "{}", warnings[0]);
        assert!(warnings[0].contains("valence"), "{}", warnings[0]);
    }

    /// The file holds SD records, so only the name check can refuse it.
    #[rstest]
    #[case("mols.mol2")]
    #[case("mols.gz")]
    #[case("mols")]
    #[case("mols.sdf.csv")]
    fn a_file_that_is_not_an_sd_file_is_refused_before_reading(#[case] name: &str) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(name);
        std::fs::copy(locate_data("drugs-3d.sdf"), &path).unwrap();

        let error = read_molecules(&path, true).err().unwrap();

        assert_eq!(
            error.to_string(),
            format!(
                "cannot read molecules from {name}: only SD files are supported, named \
                 *.sdf or *.sdf.gz"
            )
        );
    }

    #[test]
    fn a_missing_file_is_refused_before_reading() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("missing.sdf");

        let error = read_molecules(&path, true).err().unwrap();

        assert_eq!(
            error.to_string(),
            format!(
                "cannot read molecules from {}: no such file",
                path.display()
            )
        );
    }

    /// New in the port: a 2D file gets a flat 3D conformer per record, as RDKit gives.
    #[test]
    fn a_2d_file_gives_one_flat_conformer_per_record() {
        let mols: Vec<_> = read_molecules(locate_data("chembl26-oral-approved.sdf"), true)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();

        assert_eq!(mols.len(), 983);
        assert_eq!(get_title(&mols[0]), "CHEMBL2336071");
        assert!(mols.iter().all(|mol| mol.conformers_3d().len() == 1));
        let coords = mols[0].conformers_3d()[0].coordinates();
        assert!(coords.iter().all(|point| point[2] == 0.0));
    }

    /// New in the port: a gzip file cut short yields the molecules before the cut,
    /// then one error, and ends, rather than failing on the same bytes forever.
    /// Python's `gzip` raises `EOFError` here; a short file must not pass for a
    /// complete one.
    #[test]
    fn a_truncated_gzip_file_ends_with_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = super::common::write_truncated_gzip(dir.path());

        let (items, warnings) =
            capture_warnings(|| read_molecules(&path, true).unwrap().collect::<Vec<_>>());

        let (last, read) = items.split_last().unwrap();
        assert!(read.iter().all(Result::is_ok));
        assert!(read.len() < 6);
        let message = last.as_ref().unwrap_err().to_string();
        let prefix = format!("cannot read molecules from {}: ", path.display());
        assert!(message.starts_with(&prefix), "{message}");
        assert_eq!(warnings, Vec::<String>::new());
    }

    /// New in the port: the table functions stop at the error item.
    #[test]
    fn a_table_of_a_truncated_gzip_file_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let path = super::common::write_truncated_gzip(dir.path());
        let mols = read_molecules(&path, true).unwrap();

        let error = get_usr_moment_table(mols, &MomentOptions::default()).unwrap_err();

        assert!(
            matches!(error, usr::Error::UnreadableFile { .. }),
            "{error}"
        );
    }
}
