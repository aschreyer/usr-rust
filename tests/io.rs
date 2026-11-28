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
