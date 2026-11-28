//! The `usr` and `usrcat` command lines, each with `generate` and `search`.
//!
//! Not part of the library's API: the two binaries in `src/bin` call [`run`], and the
//! module is public only so they can. `usr` works on the 12 USR moments and `usrcat`
//! on the 60 USRCAT moments; they share their options, logging and error handling.
//! Each command parses its options, calls the library and writes CSV; the logic is in
//! the library.
//!
//! Results go to stdout, or to the file `--out` names. Errors and log records go to
//! stderr, so `usr search ... > hits.csv` captures only the results. Log records show
//! from `WARN` up; `--verbose` adds the library's `INFO` and `DEBUG` records.
//!
//! Exit codes: 0 for success, also when the reader of stdout closes the pipe early
//! (`usr search ... | head`); 2 for a caller's mistake, such as a file in the wrong
//! format, with one line on stderr, as clap's own usage errors do; and 101 for an
//! internal fault, which is Rust's exit code for a panic (the Python package exits 1).
//!
//! # Design
//!
//! - **clap's derive API**: the structs below are the command line, and their doc
//!   comments are its help text. `usr` and `usrcat` differ only in `--weights`, so
//!   their parsers share `GenerateArgs` and `SearchArgs` and each binary converts
//!   its own parse into one `Command`.
//! - **`main` returns [`ExitCode`]** rather than calling `std::process::exit`, so
//!   destructors run and buffered output is flushed before the process ends.
//! - **A closed pipe is an [`io::ErrorKind::BrokenPipe`] error.** Rust ignores the
//!   `SIGPIPE` signal that would kill a C program, so a write to a closed pipe fails
//!   with that error, which travels up through `?` like any other; [`run`] maps it to
//!   success.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};

use crate::chem::get_usrcat_atom_types;
use crate::io::{read_moment_table, write_hits, write_moment_table};
use crate::molecule::{
    MomentOptions, get_usr_moment_table, get_usrcat_moment_table, read_molecules,
};
use crate::moments::{MomentTable, NUM_MOMENTS, NUM_USRCAT_MOMENTS};
use crate::search::{ScreenOptions, screen};
use crate::similarity::Weights;

/// Which command line runs: the descriptor its commands compute and search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Descriptor {
    /// `usr`: the 12 USR moments.
    Usr,
    /// `usrcat`: the 60 USRCAT moments.
    Usrcat,
}

/// Calculate USR (Ultrafast Shape Recognition) moments and search by shape.
///
/// Use generate to write a moments database from an SD file, and search to score it
/// against query molecules. Results go to stdout unless --out names a file. For
/// pharmacophore-aware shape search, use usrcat.
#[derive(Debug, Parser)]
#[command(name = "usr", version, arg_required_else_help = true)]
struct UsrCli {
    #[command(flatten)]
    global: GlobalArgs,
    #[command(subcommand)]
    command: UsrCommand,
}

#[derive(Debug, Subcommand)]
enum UsrCommand {
    /// Calculate the USR moments of every conformer in an SD file.
    ///
    /// Writes a CSV with one row per conformer: Title, Conformer and the moments M1 to
    /// M12. The CSV is a database for usr search. A record that cannot be read is
    /// skipped with a warning.
    #[command(arg_required_else_help = true)]
    Generate(GenerateArgs),
    /// Score every database conformer against every query conformer, best first.
    ///
    /// Writes a CSV with one row per hit: Query, QueryConformer, Title, Conformer and
    /// Score. Score is the USR similarity, from 1 for identical moments towards 0. The
    /// hits of each query conformer are in descending score order. --explicit-h
    /// applies to an SD query, and should match the setting the database was
    /// generated with.
    #[command(arg_required_else_help = true)]
    Search(SearchArgs),
}

/// Calculate USRCAT moments and search by shape and pharmacophore.
///
/// USRCAT (USR with CREDO atom types) adds the moments of hydrophobic, aromatic,
/// hydrogen-bond acceptor and donor atoms to the USR moments of all atoms. Use
/// generate to write a moments database from an SD file, and search to score it
/// against query molecules. Results go to stdout unless --out names a file.
#[derive(Debug, Parser)]
#[command(name = "usrcat", version, arg_required_else_help = true)]
struct UsrcatCli {
    #[command(flatten)]
    global: GlobalArgs,
    #[command(subcommand)]
    command: UsrcatCommand,
}

#[derive(Debug, Subcommand)]
enum UsrcatCommand {
    /// Calculate the USRCAT moments of every conformer in an SD file.
    ///
    /// Writes a CSV with one row per conformer: Title, Conformer and the moments M1 to
    /// M60, twelve each for all atoms and for the hydrophobic, aromatic, acceptor and
    /// donor atoms. The CSV is a database for usrcat search. A record that cannot be
    /// read is skipped with a warning.
    #[command(arg_required_else_help = true)]
    Generate(GenerateArgs),
    /// Score every database conformer against every query conformer, best first.
    ///
    /// Writes a CSV with one row per hit: Query, QueryConformer, Title, Conformer and
    /// Score. Score is the weighted USRCAT similarity, from 1 for identical moments
    /// towards 0. The hits of each query conformer are in descending score order.
    /// --explicit-h applies to an SD query, and should match the setting the database
    /// was generated with.
    #[command(arg_required_else_help = true)]
    Search(UsrcatSearchArgs),
}

#[derive(Debug, Args)]
struct GlobalArgs {
    /// Log progress at DEBUG level.
    #[arg(short, long, global = true)]
    verbose: bool,
}

#[derive(Debug, Args)]
struct GenerateArgs {
    /// SD file of 3D conformers, *.sdf or *.sdf.gz.
    #[arg(value_name = "SDF", value_parser = parse_existing_file)]
    sdf: PathBuf,
    #[command(flatten)]
    output: OutputArgs,
}

#[derive(Debug, Args)]
struct SearchArgs {
    /// Query conformers: an SD file (*.sdf, *.sdf.gz) or a moments CSV (*.csv).
    #[arg(value_name = "QUERY", value_parser = parse_existing_file)]
    query: PathBuf,
    /// Moments CSV written by the generate command.
    #[arg(value_name = "DATABASE", value_parser = parse_existing_file)]
    database: PathBuf,
    /// Keep the N best hits per query conformer. By default every row is kept.
    #[arg(short = 'n', long, value_name = "N")]
    top: Option<NonZeroUsize>,
    #[command(flatten)]
    output: OutputArgs,
}

#[derive(Debug, Args)]
struct UsrcatSearchArgs {
    #[command(flatten)]
    search: SearchArgs,
    /// Weigh each block of 12 moments, all atoms first, then hydrophobic, aromatic,
    /// acceptor and donor atoms: such as 1,0.5,0.5,1,1. Weights are non-negative and
    /// not all zero. By default each weighs 1.
    #[arg(short, long, value_name = "W1,W2,...", allow_hyphen_values = true)]
    weights: Option<String>,
}

#[derive(Debug, Args)]
struct OutputArgs {
    /// Write the CSV to this file instead of stdout.
    #[arg(short, long = "out", value_name = "OUT")]
    out: Option<PathBuf>,
    /// Count the coordinates of explicit hydrogen atoms in the SD file. By default
    /// they are removed first.
    #[arg(long)]
    explicit_h: bool,
}

/// One command, whichever command line parsed it.
enum Command {
    Generate(GenerateArgs),
    Search(SearchArgs, Option<String>),
}

/// A failure of a command: one line on stderr and exit code 2.
#[derive(Debug, thiserror::Error)]
enum CliError {
    #[error(transparent)]
    Library(#[from] crate::Error),
    #[error("cannot read {}: {source}", .path.display())]
    Input { path: PathBuf, source: io::Error },
    #[error("cannot write {}: {source}", .path.display())]
    Output { path: PathBuf, source: io::Error },
    #[error("{0}")]
    Usage(String),
}

impl CliError {
    /// Return whether the reader of stdout closed the pipe.
    fn is_broken_pipe(&self) -> bool {
        matches!(self, Self::Library(crate::Error::Io(error))
            if error.kind() == io::ErrorKind::BrokenPipe)
    }
}

/// Parse the command line of `descriptor`, run the command and return the exit code.
pub fn run(descriptor: Descriptor) -> ExitCode {
    let (verbose, command) = match descriptor {
        Descriptor::Usr => {
            let cli = UsrCli::parse();
            let command = match cli.command {
                UsrCommand::Generate(args) => Command::Generate(args),
                UsrCommand::Search(args) => Command::Search(args, None),
            };
            (cli.global.verbose, command)
        }
        Descriptor::Usrcat => {
            let cli = UsrcatCli::parse();
            let command = match cli.command {
                UsrcatCommand::Generate(args) => Command::Generate(args),
                UsrcatCommand::Search(args) => Command::Search(args.search, args.weights),
            };
            (cli.global.verbose, command)
        }
    };
    configure_logging(verbose);

    let result = match command {
        Command::Generate(args) => generate(descriptor, &args),
        Command::Search(args, weights) => search(descriptor, &args, weights.as_deref()),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) if error.is_broken_pipe() => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::from(2)
        }
    }
}

/// Log to stderr: the library's records from `INFO` with `verbose`, else from `WARN`,
/// and other crates' from `WARN`.
fn configure_logging(verbose: bool) {
    let level = if verbose {
        log::LevelFilter::Debug
    } else {
        log::LevelFilter::Warn
    };
    env_logger::Builder::new()
        .filter_level(log::LevelFilter::Warn)
        .filter_module("usr", level)
        .format(|buffer, record| writeln!(buffer, "{:<5} {}", record.level(), record.args()))
        .target(env_logger::Target::Stderr)
        .init();
}

/// Return `text` as a path if it names an existing file, for clap to check arguments.
fn parse_existing_file(text: &str) -> Result<PathBuf, String> {
    let path = PathBuf::from(text);
    if path.is_dir() {
        return Err("it is a directory, not a file".to_owned());
    }
    if !path.exists() {
        return Err("file does not exist".to_owned());
    }

    Ok(path)
}

/// Calculate the moments of an SD file and write them as CSV.
fn generate(descriptor: Descriptor, args: &GenerateArgs) -> Result<(), CliError> {
    let explicit_h = args.output.explicit_h;
    // Every moment is calculated before the output opens: no partial file.
    let table = build_table(descriptor, &args.sdf, explicit_h)?;

    write_output(args.output.out.as_deref(), |writer| {
        write_moment_table(&table, writer)
    })
}

/// Score a database against queries and write the hits as CSV.
fn search(
    descriptor: Descriptor,
    args: &SearchArgs,
    weights: Option<&str>,
) -> Result<(), CliError> {
    let weight_values = weights.map(parse_weights).transpose()?;
    let database = read_table(&args.database)?;
    let width = database.width();
    let name = args
        .database
        .file_name()
        .unwrap_or_default()
        .to_string_lossy();
    let weights = match descriptor {
        Descriptor::Usr if width != NUM_MOMENTS => {
            return Err(CliError::Usage(format!(
                "{name} holds {width} moments per row, not the {NUM_MOMENTS} of USR: search \
                 it with usrcat search"
            )));
        }
        Descriptor::Usrcat if width == NUM_MOMENTS => {
            return Err(CliError::Usage(format!(
                "{name} holds the {NUM_MOMENTS} moments of USR, not USRCAT moments: search \
                 it with usr search"
            )));
        }
        // Checked before the query is read: a wrong --weights fails fast.
        _ => weight_values
            .map(|values| Weights::new(values, width))
            .transpose()?,
    };

    let explicit_h = args.output.explicit_h;
    let query = if is_csv(&args.query) {
        read_table(&args.query)?
    } else if descriptor == Descriptor::Usrcat && width != NUM_USRCAT_MOMENTS {
        return Err(CliError::Usage(format!(
            "{name} holds {width} moments per row, not the {NUM_USRCAT_MOMENTS} of USRCAT: \
             pass a moments CSV with {width} moments as the query"
        )));
    } else {
        build_table(descriptor, &args.query, explicit_h)?
    };
    let options = ScreenOptions {
        top: args.top,
        weights,
    };
    let hits = screen(&query, &database, options)?;

    write_output(args.output.out.as_deref(), |writer| {
        write_hits(hits, writer).map(drop)
    })
}

/// Return the moments of every conformer in an SD file.
fn build_table(
    descriptor: Descriptor,
    path: &Path,
    explicit_h: bool,
) -> Result<MomentTable, CliError> {
    let mols = read_molecules(path, !explicit_h)?;
    let options = MomentOptions {
        explicit_h,
        ..Default::default()
    };
    let table = match descriptor {
        Descriptor::Usr => get_usr_moment_table(mols, &options)?,
        Descriptor::Usrcat => get_usrcat_moment_table(mols, &options, get_usrcat_atom_types())?,
    };

    Ok(table)
}

/// Return the moment table of a moments CSV.
fn read_table(path: &Path) -> Result<MomentTable, CliError> {
    let file = File::open(path).map_err(|source| CliError::Input {
        path: path.to_owned(),
        source,
    })?;

    Ok(read_moment_table(io::BufReader::new(file))?)
}

/// Return whether `path` names a moments CSV rather than an SD file.
fn is_csv(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("csv"))
}

/// Return the weights of a comma-separated `--weights` value.
fn parse_weights(text: &str) -> Result<Vec<f64>, CliError> {
    text.split(',')
        .map(|value| value.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| {
            CliError::Usage(format!(
                "--weights must be numbers separated by commas, such as 1,0.5,0.5,1,1, not \
                 '{text}'"
            ))
        })
}

/// Run `write` on the file at `out`, or on stdout if `None`, buffered, and flush.
fn write_output(
    out: Option<&Path>,
    write: impl FnOnce(&mut dyn Write) -> crate::Result<()>,
) -> Result<(), CliError> {
    let Some(path) = out else {
        let mut writer = BufWriter::new(io::stdout().lock());
        write(&mut writer)?;
        // An error here stays a library I/O error, so a closed pipe is recognised.
        return Ok(writer.flush().map_err(crate::Error::from)?);
    };
    let name_path = |source| CliError::Output {
        path: path.to_owned(),
        source,
    };
    let mut writer = BufWriter::new(File::create(path).map_err(name_path)?);
    match write(&mut writer) {
        Err(crate::Error::Io(source)) => return Err(name_path(source)),
        result => result?,
    }

    writer.flush().map_err(name_path)
}
