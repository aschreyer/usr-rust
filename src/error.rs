//! The crate's one error type.
//!
//! Every fallible function returns [`Result<T, Error>`](Result). A variant names one
//! kind of mistake and carries the offending values, and its message says what was
//! wrong in one line, as the command lines print it after `error: `.
//!
//! # Design
//!
//! One crate-wide `enum` rather than an error type per module: the modules call one
//! another (`screen` validates weights, the molecule functions validate subsets), and
//! one type lets `?` pass any of their errors on without conversions. The enum is
//! `#[non_exhaustive]`, so adding a variant later is not a breaking change: callers
//! that `match` must keep a `_` arm. [`thiserror`] derives `Display` and
//! `std::error::Error` from the `#[error(...)]` attributes; the messages follow the
//! Python package's, so the two report a mistake in the same words. `Error` is
//! `Send + Sync + 'static`, so it can cross threads and sit in a `Box<dyn Error>`.

use std::fmt;
use std::path::PathBuf;

/// Any error, boxed, as cosmolkit's errors are carried inside [`Error`].
///
/// The field that holds one is named `reason`, not `source`: its text is part of the
/// variant's message, and thiserror would also report a `source` field as the cause,
/// so a reporter that prints the cause chain would print it twice.
pub type BoxedError = Box<dyn std::error::Error + Send + Sync>;

/// A specialised [`Result`](std::result::Result) whose error is [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;

/// Everything that can go wrong in this crate.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// Moments of a conformer without atoms were requested.
    #[error("cannot calculate {descriptor} moments of zero atoms")]
    ZeroAtoms {
        /// `USR` or `USRCAT`.
        descriptor: &'static str,
    },

    /// An atom subset holds an index outside the atoms it indexes.
    #[error(
        "subsets[{subset}] holds the atom index {index}, outside {}",
        describe_index_range(*.num_atoms)
    )]
    SubsetIndexOutOfRange {
        /// The position of the subset in the list of subsets.
        subset: usize,
        /// The offending atom index.
        index: usize,
        /// The number of atoms the subsets index.
        num_atoms: usize,
    },

    /// An atom subset holds an index more than once.
    #[error("subsets[{subset}] holds the atom index {index} more than once")]
    SubsetIndexRepeated {
        /// The position of the subset in the list of subsets.
        subset: usize,
        /// The repeated atom index.
        index: usize,
    },

    /// Atom subsets were applied to coordinates of a different number of atoms.
    #[error("the subsets index {expected} atoms, but the coordinates hold {actual}")]
    AtomCountMismatch {
        /// The number of atoms the subsets were validated for.
        expected: usize,
        /// The number of atoms in the coordinates.
        actual: usize,
    },

    /// A moment table was given a width that is not a positive multiple of 12.
    #[error(
        "a moment table holds a positive multiple of {block} moments per row, not {width}",
        block = crate::moments::NUM_MOMENTS
    )]
    TableWidth {
        /// The refused number of moments per row.
        width: usize,
    },

    /// A row of moments does not fit the width of its table.
    #[error("this moment table holds {expected} moments per row, not {actual}")]
    RowWidth {
        /// The width of the table.
        expected: usize,
        /// The number of moments in the row.
        actual: usize,
    },

    /// Two sets of moments to compare differ in length, or are empty.
    #[error(
        "cannot calculate {descriptor} similarities: the moments must be of the same, \
         positive length, not {left} and {right}"
    )]
    MomentLengths {
        /// `USR` or `USRCAT`.
        descriptor: &'static str,
        /// The length of the first set.
        left: usize,
        /// The length of the second set.
        right: usize,
    },

    /// A number of moments that does not split into blocks of 12.
    #[error(
        "moments come in blocks of {block}, so {num_moments} moments cannot be weighted",
        block = crate::moments::NUM_MOMENTS
    )]
    UnweightableMoments {
        /// The refused number of moments.
        num_moments: usize,
    },

    /// Weights that do not hold one weight per block of moments.
    #[error(
        "weights must hold one weight per block of {block} moments, {expected} in all, \
         not {actual}",
        block = crate::moments::NUM_MOMENTS
    )]
    WeightCount {
        /// The number of blocks.
        expected: usize,
        /// The number of weights given.
        actual: usize,
    },

    /// A weight that is negative, NaN or infinite.
    #[error("weights must be finite and non-negative, not {}", FloatList(.weights))]
    InvalidWeight {
        /// The refused weights.
        weights: Vec<f64>,
    },

    /// Weights that are all zero, which would score every pair 1.
    #[error("weights must not all be zero, not {}", FloatList(.weights))]
    ZeroWeights {
        /// The refused weights.
        weights: Vec<f64>,
    },

    /// A query and a database of different descriptors.
    #[error(
        "the query has {query} moments per row and the database {database}: both must \
         hold the same descriptor"
    )]
    DescriptorMismatch {
        /// The width of the query table.
        query: usize,
        /// The width of the database table.
        database: usize,
    },

    /// A moments CSV header for a number of moments that is not a positive multiple of 12.
    #[error(
        "a moments CSV holds a positive multiple of {block} moments, not {num_moments}",
        block = crate::moments::NUM_MOMENTS
    )]
    HeaderWidth {
        /// The refused number of moments.
        num_moments: usize,
    },

    /// A CSV whose header is not that of a moments CSV.
    #[error(
        "not a moments CSV: the header must be Title,Conformer,M1,...,Mn for n a positive \
         multiple of {block}, not {}",
        if .header.is_empty() { "empty" } else { .header.as_str() },
        block = crate::moments::NUM_MOMENTS
    )]
    NotMomentsCsv {
        /// The header found, its fields joined by commas.
        header: String,
    },

    /// A row of a moments CSV with the wrong number of fields.
    #[error("line {line} of the moments CSV has {actual} fields, not {expected}")]
    FieldCount {
        /// The line of the row, from 1.
        line: u64,
        /// The number of fields found.
        actual: usize,
        /// The number of fields in the header.
        expected: usize,
    },

    /// A row of a moments CSV with a conformer id or a moment that does not parse.
    #[error(
        "line {line} of the moments CSV is not a title, an integer conformer id and \
         {num_moments} numbers: {reason}"
    )]
    InvalidField {
        /// The line of the row, from 1.
        line: u64,
        /// The number of moments per row.
        num_moments: usize,
        /// Which field failed to parse, and why.
        reason: String,
    },

    /// A CSV that cannot be parsed at all, such as one that is not UTF-8.
    #[error(transparent)]
    Csv(csv::Error),

    /// Reading or writing failed.
    #[error(transparent)]
    Io(#[from] std::io::Error),

    /// A path that does not name a file.
    #[error("cannot read molecules from {}: no such file", .path.display())]
    NoSuchFile {
        /// The path given.
        path: PathBuf,
    },

    /// A file whose name does not end in `.sdf` or `.sdf.gz`.
    #[error(
        "cannot read molecules from {name}: only SD files are supported, named *.sdf or \
         *.sdf.gz"
    )]
    NotSdFile {
        /// The file name given.
        name: String,
    },

    /// A SMARTS that is empty or does not parse.
    #[error("smarts[{index}] is not a valid SMARTS: '{smarts}'")]
    InvalidSmarts {
        /// The position of the SMARTS in the list.
        index: usize,
        /// The refused SMARTS.
        smarts: String,
    },

    /// The chemistry toolkit failed on a molecule.
    #[error("{context}: {reason}")]
    Chemistry {
        /// What was being done.
        context: &'static str,
        /// The toolkit's error.
        reason: BoxedError,
    },

    /// An SD file that stops being readable part-way, such as a truncated gzip file.
    #[error("cannot read molecules from {}: {reason}", .path.display())]
    UnreadableFile {
        /// The path of the file.
        path: PathBuf,
        /// The toolkit's error.
        reason: BoxedError,
    },
}

/// A `csv` error that wraps an I/O error becomes [`Error::Io`], so that a closed
/// pipe is recognisable by its [`std::io::ErrorKind`] whichever writer failed.
impl From<csv::Error> for Error {
    fn from(error: csv::Error) -> Self {
        if !error.is_io_error() {
            return Self::Csv(error);
        }
        match error.into_kind() {
            csv::ErrorKind::Io(error) => Self::Io(error),
            _ => unreachable!("is_io_error() promised an I/O error"),
        }
    }
}

/// Describe the valid atom indices, `0 to n - 1`, for an error message.
fn describe_index_range(num_atoms: usize) -> String {
    match num_atoms.checked_sub(1) {
        Some(last) => format!("0 to {last}"),
        None => "the atoms: there are none".to_owned(),
    }
}

/// Formats floats as a Python list does, `[1.0, nan, inf]`, so messages match the
/// Python package's.
struct FloatList<'a>(&'a [f64]);

impl fmt::Display for FloatList<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str("[")?;
        for (position, value) in self.0.iter().enumerate() {
            if position > 0 {
                formatter.write_str(", ")?;
            }
            formatter.write_str(&crate::io::format_float(*value))?;
        }
        formatter.write_str("]")
    }
}

/// `Error` must stay usable across threads and in boxed errors; this fails to compile
/// if a variant breaks that.
const _: () = {
    const fn require_send_sync<T: Send + Sync + 'static>() {}
    require_send_sync::<Error>();
};
