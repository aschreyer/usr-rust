//! Reading and writing moments and search results as CSV.
//!
//! [`write_moment_table`] and [`read_moment_table`] store a [`MomentTable`] as CSV
//! with the columns of [`make_moment_header`]: `Title`, `Conformer` and `M1` to `Mn`,
//! where `n` is 12 for USR and 60 for USRCAT. That is the database format of the
//! `generate` and `search` commands of `usr` and `usrcat`, and of the Python package.
//! [`write_hits`] writes the hits of [`search::screen`](crate::search::screen) with
//! the columns of [`HIT_HEADER`]. SD files are read by `molecule::read_molecules`
//! (feature `cosmolkit`).
//!
//! # Design
//!
//! The functions take any [`std::io::Write`] or [`std::io::Read`], by value: a `File`,
//! `stdout().lock()`, a `Vec<u8>`, or a `&mut` of any of them, since `&mut W` is a
//! writer too. Opening and closing files is the caller's business, which keeps the
//! functions free of path handling. A moment is written with the fewest digits that
//! read back as the same `f64` (Rust's `{:?}` formatting, as Python's `repr`), so a
//! table survives a round trip exactly.

use std::io;

use crate::error::{Error, Result};
use crate::moments::{MomentTable, NUM_MOMENTS};
use crate::search::Hit;

/// The header of a search result CSV: the query row, the database row and the score.
pub const HIT_HEADER: [&str; 5] = ["Query", "QueryConformer", "Title", "Conformer", "Score"];

/// Return the header of a moments CSV: the molecule, the conformer id and the moments.
///
/// # Errors
///
/// [`Error::HeaderWidth`] unless `num_moments` is a positive multiple of 12.
///
/// # Examples
///
/// ```
/// use usr::io::make_moment_header;
///
/// let header = make_moment_header(24)?;
/// assert_eq!(header[..4], ["Title", "Conformer", "M1", "M2"]);
/// assert_eq!(header.last().unwrap(), "M24");
/// # Ok::<(), usr::Error>(())
/// ```
pub fn make_moment_header(num_moments: usize) -> Result<Vec<String>> {
    if num_moments == 0 || !num_moments.is_multiple_of(NUM_MOMENTS) {
        return Err(Error::HeaderWidth { num_moments });
    }
    let names = ["Title", "Conformer"].map(String::from);
    let moments = (1..=num_moments).map(|number| format!("M{number}"));

    Ok(names.into_iter().chain(moments).collect())
}

/// Format a float as Python's `repr` does: the fewest digits that read back as the
/// same value, `nan` for NaN, and an exponent with a sign and at least two digits.
///
/// Rust's `{:?}` already picks the shortest round-trip digits and switches to an
/// exponent where Python does; only the spelling of NaN and of the exponent differ
/// (`NaN`, `1e-5` and `1e16` against `nan`, `1e-05` and `1e+16`).
pub(crate) fn format_float(value: f64) -> String {
    if value.is_nan() {
        return "nan".to_owned();
    }
    let text = format!("{value:?}");
    let Some((mantissa, exponent)) = text.split_once('e') else {
        return text;
    };
    let (sign, digits) = match exponent.strip_prefix('-') {
        Some(digits) => ('-', digits),
        None => ('+', exponent),
    };

    format!("{mantissa}e{sign}{digits:0>2}")
}

/// Write a moment table as CSV, one row per conformer.
///
/// The columns are [`make_moment_header`] of the table's width. Each moment is
/// written with the digits that recover it exactly, and an undefined moment as `nan`.
///
/// # Errors
///
/// [`Error::Io`] if writing fails.
///
/// # Examples
///
/// ```
/// use usr::io::write_moment_table;
/// use usr::moments::MomentTable;
///
/// let mut table = MomentTable::new(12)?;
/// table.push_row("benzene", 0, &[0.5; 12])?;
/// let mut csv = Vec::new();
/// write_moment_table(&table, &mut csv)?;
/// assert!(String::from_utf8(csv).unwrap().starts_with("Title,Conformer,M1,"));
/// # Ok::<(), usr::Error>(())
/// ```
pub fn write_moment_table(table: &MomentTable, writer: impl io::Write) -> Result<()> {
    let mut csv = csv::Writer::from_writer(writer);
    csv.write_record(make_moment_header(table.width())?)?;
    for row in table.rows() {
        csv.write_field(row.title)?;
        csv.write_field(row.conformer.to_string())?;
        for &moment in row.moments {
            csv.write_field(format_float(moment))?;
        }
        csv.write_record(None::<&[u8]>)?;
    }
    csv.flush()?;
    log::info!("wrote {} rows of moments", table.len());

    Ok(())
}

/// Read a moment table from CSV, as [`write_moment_table`] writes it.
///
/// The width of the table is the number of moments the header names. Fields may be
/// surrounded by spaces; a moment may be `nan` or `inf`. Two details differ from the
/// Python package: blank lines are skipped, as the `csv` crate skips them, where
/// Python reports a row of 0 fields; and a conformer id must be non-negative, as an
/// id is a `usize`.
///
/// # Errors
///
/// [`Error::NotMomentsCsv`] if the header is not [`make_moment_header`] of a positive
/// multiple of 12; [`Error::FieldCount`] if a row has the wrong number of fields;
/// [`Error::InvalidField`] if a conformer id is not a non-negative integer or a
/// moment is not a number; [`Error::Csv`] or [`Error::Io`] if the input cannot be
/// read as CSV or UTF-8 text. Each row error names its line, counted in the input
/// whatever its line endings.
///
/// # Examples
///
/// ```
/// use usr::io::read_moment_table;
///
/// let text = "Title,Conformer,M1,M2,M3,M4,M5,M6,M7,M8,M9,M10,M11,M12\n\
///             benzene,0,1,2,3,4,5,6,7,8,9,10,11,nan\n";
/// let table = read_moment_table(text.as_bytes())?;
/// assert_eq!(table.width(), 12);
/// assert!(table.rows().next().unwrap().moments[11].is_nan());
/// # Ok::<(), usr::Error>(())
/// ```
pub fn read_moment_table(mut reader: impl io::Read) -> Result<MomentTable> {
    // Read whole, so that a row's line can be counted from its byte offset: the `csv`
    // crate's own line numbers are off by one in files with CRLF line endings.
    let mut text = String::new();
    reader.read_to_string(&mut text)?;
    let mut lines = LineCounter::new(&text);
    let mut csv = csv::ReaderBuilder::new()
        .has_headers(false)
        .flexible(true)
        .from_reader(text.as_bytes());
    let mut records = csv.records();
    let header = records.next().transpose()?.unwrap_or_default();
    let num_moments = header.len().saturating_sub(2);
    let is_moment_header = make_moment_header(num_moments)
        .is_ok_and(|expected| header.iter().eq(expected.iter().map(String::as_str)));
    if !is_moment_header {
        return Err(Error::NotMomentsCsv {
            header: header.iter().collect::<Vec<_>>().join(","),
        });
    }

    let mut table = MomentTable::new(num_moments)?;
    let mut moments = Vec::with_capacity(num_moments);
    for record in records {
        let record = record?;
        let line = lines.locate(record.position().map_or(0, csv::Position::byte));
        if record.len() != header.len() {
            return Err(Error::FieldCount {
                line,
                actual: record.len(),
                expected: header.len(),
            });
        }
        let invalid = |reason: String| Error::InvalidField {
            line,
            num_moments,
            reason,
        };
        let conformer = record[1].trim().parse::<usize>().map_err(|error| {
            invalid(format!(
                "conformer id '{}' is not an integer: {error}",
                &record[1]
            ))
        })?;
        moments.clear();
        for field in record.iter().skip(2) {
            let moment = field
                .trim()
                .parse::<f64>()
                .map_err(|error| invalid(format!("moment '{field}' is not a number: {error}")))?;
            moments.push(moment);
        }
        table.push_row(&record[0], conformer, &moments)?;
    }

    Ok(table)
}

/// Counts the lines of a text up to a byte offset, for offsets that only increase.
struct LineCounter<'a> {
    text: &'a [u8],
    byte: usize,
    line: u64,
}

impl<'a> LineCounter<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            text: text.as_bytes(),
            byte: 0,
            line: 1,
        }
    }

    /// Return the line, from 1, of the record that the `csv` crate places at `offset`.
    ///
    /// The `csv` crate reports a record's offset before the line endings, and blank
    /// lines, that precede it, so those are skipped first.
    #[expect(
        clippy::naive_bytecount,
        reason = "moments CSVs are small; a SIMD byte counter is not worth a dependency"
    )]
    fn locate(&mut self, offset: u64) -> u64 {
        let mut offset =
            usize::try_from(offset).map_or(self.text.len(), |o| o.min(self.text.len()));
        while matches!(self.text.get(offset), Some(b'\r' | b'\n')) {
            offset += 1;
        }
        let newlines = self.text[self.byte..offset]
            .iter()
            .filter(|&&b| b == b'\n')
            .count();
        self.line += newlines as u64;
        self.byte = offset;
        self.line
    }
}

/// Write search results as CSV, one row per hit, in the order given, and return the
/// number of hits.
///
/// The columns are [`HIT_HEADER`]. Each hit is written as it arrives, so a lazy
/// iterator such as [`screen`](crate::search::screen)'s scores as it writes.
///
/// # Errors
///
/// [`Error::Io`] if writing fails.
pub fn write_hits<'a>(
    hits: impl IntoIterator<Item = Hit<'a>>,
    writer: impl io::Write,
) -> Result<usize> {
    let mut csv = csv::Writer::from_writer(writer);
    csv.write_record(HIT_HEADER)?;
    let mut count = 0;
    for hit in hits {
        csv.write_record([
            hit.query,
            &hit.query_conformer.to_string(),
            hit.title,
            &hit.conformer.to_string(),
            &format_float(hit.score),
        ])?;
        count += 1;
    }
    csv.flush()?;
    log::info!("wrote {count} hits");

    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::format_float;

    /// Checked against Python: `repr` of each value, in Python 3.15.
    #[test]
    fn floats_are_formatted_as_python_repr_formats_them() {
        let cases = [
            (1.0, "1.0"),
            (0.25, "0.25"),
            (-0.0, "-0.0"),
            (f64::NAN, "nan"),
            (f64::INFINITY, "inf"),
            (f64::NEG_INFINITY, "-inf"),
            (1e-300, "1e-300"),
            (1e-5, "1e-05"),
            (0.0001, "0.0001"),
            (6.351_296_859_973_670_5e-6, "6.3512968599736705e-06"),
            (1e15, "1000000000000000.0"),
            (1e16, "1e+16"),
            (1.5e308, "1.5e+308"),
            (0.1 + 0.2, "0.30000000000000004"),
        ];
        for (value, expected) in cases {
            assert_eq!(format_float(value), expected);
        }
    }
}
