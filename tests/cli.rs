//! Tests for the `usr` and `usrcat` command lines: commands, streams, exit codes.
//!
//! Ports `tests/unit/test_cli.py`. The binaries run as child processes through
//! `assert_cmd`, the counterpart of Typer's `CliRunner`. stdout carries only results,
//! so each test parses it as CSV; diagnostics go to stderr. Messages from clap, such as
//! a missing file or `--top 0`, are clap's own words rather than Typer's.
#![cfg(feature = "cli")]

mod common;

use std::io::Read;
use std::path::Path;
use std::process::Stdio;

use assert_cmd::Command;
use common::{DRUG_NAMES, HitRow, assert_close, locate_data, parse_hits, read_reference_text};
use predicates::str::contains;
use rstest::rstest;
use tempfile::TempDir;

/// Return a command that runs the binary `name`.
fn command(name: &str) -> Command {
    let mut command = Command::cargo_bin(name).unwrap();
    // No colour in clap's or the logger's output, whatever the environment.
    command.env("NO_COLOR", "1").env_remove("RUST_LOG");
    command
}

/// The output of a finished command, as text.
struct Outcome {
    code: i32,
    stdout: String,
    stderr: String,
}

/// Run `name` with `args` and return its exit code, stdout and stderr.
fn run<S: AsRef<std::ffi::OsStr>>(name: &str, args: &[S]) -> Outcome {
    let output = command(name).args(args).output().unwrap();
    Outcome {
        code: output.status.code().unwrap(),
        stdout: String::from_utf8(output.stdout).unwrap(),
        stderr: String::from_utf8(output.stderr).unwrap(),
    }
}

/// Return the header and rows of a CSV.
fn split_csv(text: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let mut reader = csv::Reader::from_reader(text.as_bytes());
    let header = reader.headers().unwrap().iter().map(String::from).collect();
    let rows = reader
        .records()
        .map(|record| record.unwrap().iter().map(String::from).collect())
        .collect();
    (header, rows)
}

/// Return one column of a CSV, by name.
fn select_column(text: &str, name: &str) -> Vec<String> {
    let (header, rows) = split_csv(text);
    let index = header.iter().position(|column| column == name).unwrap();
    rows.into_iter()
        .map(|mut row| row.swap_remove(index))
        .collect()
}

fn drugs_sdf() -> String {
    locate_data("drugs-3d.sdf").display().to_string()
}

/// Write the moments of the six 3D drugs with `name generate` and return the path.
fn generate_database(dir: &TempDir, name: &str, file: &str, extra: &[&str]) -> String {
    let path = dir.path().join(file).display().to_string();
    let sdf = drugs_sdf();
    let mut args = vec!["generate", &sdf, "--out", &path];
    args.extend(extra);
    let outcome = run(name, &args);
    assert_eq!(outcome.code, 0, "{}", outcome.stderr);
    path
}

/// The USR moments of the six 3D drugs, written by `usr generate`.
fn make_usr_database(dir: &TempDir) -> String {
    generate_database(dir, "usr", "drugs.csv", &[])
}

/// The USRCAT moments of the six 3D drugs, written by `usrcat generate`.
fn make_usrcat_database(dir: &TempDir) -> String {
    generate_database(dir, "usrcat", "drugs-usrcat.csv", &[])
}

#[test]
fn bare_usr_shows_help_and_exits_two() {
    let outcome = run::<&str>("usr", &[]);

    assert_eq!(outcome.code, 2);
    for text in ["Usage:", "generate", "search"] {
        assert!(outcome.stderr.contains(text), "{}", outcome.stderr);
    }
}

#[test]
fn the_version_is_the_packages_own() {
    command("usr")
        .arg("--version")
        .assert()
        .code(0)
        .stdout(format!("usr {}\n", env!("CARGO_PKG_VERSION")));
}

/// The ChEMBL file is 2D: the run shows scale, not shape.
#[test]
fn generate_writes_a_row_per_record_of_a_2d_file() {
    let dir = TempDir::new().unwrap();
    let path = dir.path().join("chembl.csv");
    let sdf = locate_data("chembl26-oral-approved.sdf");

    let outcome = run(
        "usr",
        &[Path::new("generate"), &sdf, Path::new("-o"), &path],
    );

    assert_eq!(outcome.code, 0);
    assert_eq!(outcome.stdout, "");
    let (header, rows) = split_csv(&std::fs::read_to_string(&path).unwrap());
    assert_eq!(rows.len(), 983);
    assert_eq!(header, usr::io::make_moment_header(12).unwrap());
    assert_eq!(rows[0][0], "CHEMBL2336071");
}

#[test]
fn generate_writes_to_stdout_without_out() {
    let outcome = run("usr", &["generate", &drugs_sdf()]);

    assert_eq!(outcome.code, 0);
    assert_eq!(select_column(&outcome.stdout, "Title"), DRUG_NAMES);
    assert_eq!(outcome.stderr, "");
}

/// Measured in the Python package: before the fix, `--explicit-h` wrote a header and
/// no rows.
#[rstest]
#[case::usr("usr")]
#[case::usrcat("usrcat")]
fn generate_with_explicit_h_writes_different_moments(#[case] name: &str) {
    let plain = run(name, &["generate", &drugs_sdf()]);
    let outcome = run(name, &["generate", &drugs_sdf(), "--explicit-h"]);

    let with_h = select_column(&outcome.stdout, "M1");
    let without_h = select_column(&plain.stdout, "M1");
    assert_eq!(outcome.code, 0);
    assert_eq!((with_h.len(), without_h.len()), (6, 6));
    assert_ne!(with_h[0], without_h[0]);
}

#[test]
fn generate_skips_an_unreadable_record_with_a_warning() {
    let dir = TempDir::new().unwrap();
    let path = common::write_sdf_with_a_bad_record(dir.path());

    let outcome = run("usr", &[Path::new("generate"), &path]);

    assert_eq!(outcome.code, 0);
    assert_eq!(select_column(&outcome.stdout, "Title").len(), 6);
    let warning = format!(
        "WARN  skipped record 2 of {}: cosmolkit could not read it (",
        path.display()
    );
    assert!(outcome.stderr.starts_with(&warning), "{}", outcome.stderr);
}

#[test]
fn generate_refuses_a_file_that_is_not_an_sd_file() {
    let dir = TempDir::new().unwrap();
    let path = dir.path().join("mols.smi");
    std::fs::write(&path, "CCO ethanol\n").unwrap();

    let outcome = run("usr", &[Path::new("generate"), &path]);

    assert_eq!(outcome.code, 2);
    assert_eq!(outcome.stdout, "");
    assert_eq!(
        outcome.stderr,
        "error: cannot read molecules from mols.smi: only SD files are supported, named \
         *.sdf or *.sdf.gz\n"
    );
}

/// New in the port: a gzip file cut short is an error, not a short database. Python
/// fails here too, with `EOFError`.
#[test]
fn generate_refuses_a_truncated_gzip_file() {
    let dir = TempDir::new().unwrap();
    let path = common::write_truncated_gzip(dir.path());
    let out = dir.path().join("out.csv");

    let outcome = run(
        "usr",
        &[Path::new("generate"), &path, Path::new("-o"), &out],
    );

    assert_eq!(outcome.code, 2);
    let prefix = format!("error: cannot read molecules from {}: ", path.display());
    assert!(outcome.stderr.starts_with(&prefix), "{}", outcome.stderr);
    assert!(!out.exists());
}

#[test]
fn generate_refuses_a_missing_file() {
    let dir = TempDir::new().unwrap();
    let path = dir.path().join("missing.sdf");

    let outcome = run("usr", &[Path::new("generate"), &path]);

    assert_eq!(outcome.code, 2);
    assert!(
        outcome.stderr.contains("does not exist"),
        "{}",
        outcome.stderr
    );
}

#[test]
fn generate_refuses_an_output_in_a_missing_directory() {
    let dir = TempDir::new().unwrap();
    let path = dir.path().join("missing").join("drugs.csv");

    let outcome = run(
        "usr",
        &["generate", &drugs_sdf(), "-o", &path.display().to_string()],
    );

    assert_eq!(outcome.code, 2);
    assert!(
        outcome
            .stderr
            .starts_with(&format!("error: cannot write {}: ", path.display())),
        "{}",
        outcome.stderr
    );
    assert_eq!(outcome.stderr.lines().count(), 1);
}

#[rstest]
#[case::usr("usr", "USR")]
#[case::usrcat("usrcat", "USRCAT")]
fn verbose_logs_progress_on_stderr(#[case] name: &str, #[case] descriptor: &str) {
    let outcome = run(name, &["-v", "generate", &drugs_sdf()]);

    assert_eq!(outcome.code, 0);
    let progress = format!("calculated {descriptor} moments for 6 conformers");
    assert!(outcome.stderr.contains(&progress), "{}", outcome.stderr);
    assert_eq!(select_column(&outcome.stdout, "Title").len(), 6);
}

#[test]
fn search_finds_each_query_first_in_its_own_database() {
    let dir = TempDir::new().unwrap();
    let database = make_usr_database(&dir);

    let outcome = run("usr", &["search", &drugs_sdf(), &database, "-n", "1"]);

    assert_eq!(outcome.code, 0);
    let (header, rows) = split_csv(&outcome.stdout);
    assert_eq!(header, usr::io::HIT_HEADER);
    let found: Vec<_> = rows
        .iter()
        .map(|row| (&*row[0], &*row[2], &*row[4]))
        .collect();
    let expected: Vec<_> = DRUG_NAMES
        .iter()
        .map(|name| (*name, *name, "1.0"))
        .collect();
    assert_eq!(found, expected);
}

#[test]
fn search_keeps_every_hit_best_first_without_top() {
    let dir = TempDir::new().unwrap();
    let database = make_usr_database(&dir);
    let path = dir.path().join("hits.csv").display().to_string();

    let outcome = run("usr", &["search", &drugs_sdf(), &database, "--out", &path]);

    assert_eq!(outcome.code, 0);
    let scores: Vec<f64> = select_column(&std::fs::read_to_string(&path).unwrap(), "Score")
        .iter()
        .map(|score| score.parse().unwrap())
        .collect();
    assert_eq!(scores.len(), 36);
    for query in scores.chunks(6) {
        assert!(query.is_sorted_by(|a, b| a >= b), "{query:?}");
    }
}

#[test]
fn search_accepts_a_moments_csv_as_the_query() {
    let dir = TempDir::new().unwrap();
    let database = make_usr_database(&dir);

    let outcome = run("usr", &["search", &database, &database, "-n", "2"]);

    assert_eq!(outcome.code, 0);
    let (_, rows) = split_csv(&outcome.stdout);
    assert_eq!(rows.len(), 12);
    assert_eq!((&*rows[0][0], &*rows[0][2]), ("aspirin", "aspirin"));
}

#[rstest]
#[case::usr("usr")]
#[case::usrcat("usrcat")]
fn search_with_explicit_h_matches_a_database_generated_with_it(#[case] name: &str) {
    let dir = TempDir::new().unwrap();
    let database = generate_database(&dir, name, "drugs-h.csv", &["--explicit-h"]);

    let matched = run(
        name,
        &["search", &drugs_sdf(), &database, "--explicit-h", "-n", "1"],
    );
    let mismatched = run(name, &["search", &drugs_sdf(), &database, "-n", "1"]);

    assert!(
        select_column(&matched.stdout, "Score")
            .iter()
            .all(|score| score == "1.0")
    );
    assert!(
        !select_column(&mismatched.stdout, "Score")
            .iter()
            .any(|score| score == "1.0")
    );
}

#[test]
fn search_refuses_a_database_that_is_not_a_moments_csv() {
    let dir = TempDir::new().unwrap();
    let path = dir.path().join("hits.csv");
    std::fs::write(&path, "Query,QueryConformer,Title,Conformer,Score\n").unwrap();

    let outcome = run(
        "usr",
        &[Path::new("search"), &locate_data("drugs-3d.sdf"), &path],
    );

    assert_eq!(outcome.code, 2);
    assert_eq!(outcome.stdout, "");
    assert!(
        outcome
            .stderr
            .starts_with("error: not a moments CSV: the header must be"),
        "{}",
        outcome.stderr
    );
}

#[test]
fn search_refuses_a_top_below_one() {
    let dir = TempDir::new().unwrap();
    let database = make_usr_database(&dir);

    command("usr")
        .args(["search", &drugs_sdf(), &database, "-n", "0"])
        .assert()
        .code(2)
        .stderr(contains("invalid value '0' for '--top <N>'"));
}

/// `usr search ... | head` closes the pipe early; that is not a failure. The database
/// is the ChEMBL file, so the hits, 983 per query row, far exceed a pipe's buffer.
#[test]
fn a_closed_pipe_exits_zero() {
    let dir = TempDir::new().unwrap();
    let database = dir.path().join("chembl.csv");
    std::fs::write(&database, read_reference_text("chembl-usr.csv")).unwrap();

    let mut child = std::process::Command::new(env!("CARGO_BIN_EXE_usr"))
        .arg("search")
        .args([&database, &database])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdout = child.stdout.take().unwrap();
    let mut first = [0; 64];
    stdout.read_exact(&mut first).unwrap();
    drop(stdout);
    let output = child.wait_with_output().unwrap();

    assert!(first.starts_with(b"Query,QueryConformer"));
    assert_eq!(output.status.code(), Some(0));
    assert_eq!(String::from_utf8(output.stderr).unwrap(), "");
}

#[test]
fn usr_search_refuses_a_usrcat_database() {
    let dir = TempDir::new().unwrap();
    let database = make_usrcat_database(&dir);

    let outcome = run("usr", &["search", &drugs_sdf(), &database]);

    assert_eq!(outcome.code, 2);
    assert_eq!(outcome.stdout, "");
    assert_eq!(
        outcome.stderr,
        "error: drugs-usrcat.csv holds 60 moments per row, not the 12 of USR: search it \
         with usrcat search\n"
    );
}

#[test]
fn bare_usrcat_shows_help_and_exits_two() {
    let outcome = run::<&str>("usrcat", &[]);

    assert_eq!(outcome.code, 2);
    for text in ["USRCAT", "generate", "search"] {
        assert!(outcome.stderr.contains(text), "{}", outcome.stderr);
    }
}

#[test]
fn the_usrcat_version_is_the_packages_own() {
    command("usrcat")
        .arg("--version")
        .assert()
        .code(0)
        .stdout(format!("usrcat {}\n", env!("CARGO_PKG_VERSION")));
}

#[test]
fn usrcat_generate_writes_sixty_moments_per_record() {
    let outcome = run("usrcat", &["generate", &drugs_sdf()]);

    let (header, rows) = split_csv(&outcome.stdout);
    assert_eq!(outcome.code, 0);
    assert_eq!(header, usr::io::make_moment_header(60).unwrap());
    let titles: Vec<&str> = rows.iter().map(|row| &*row[0]).collect();
    assert_eq!(titles, DRUG_NAMES);
    assert_eq!(outcome.stderr, "");
}

#[test]
fn usrcat_search_finds_each_query_first_in_its_own_database() {
    let dir = TempDir::new().unwrap();
    let database = make_usrcat_database(&dir);

    let outcome = run("usrcat", &["search", &drugs_sdf(), &database, "-n", "1"]);

    assert_eq!(outcome.code, 0);
    let (_, rows) = split_csv(&outcome.stdout);
    let found: Vec<_> = rows
        .iter()
        .map(|row| (&*row[0], &*row[2], &*row[4]))
        .collect();
    let expected: Vec<_> = DRUG_NAMES
        .iter()
        .map(|name| (*name, *name, "1.0"))
        .collect();
    assert_eq!(found, expected);
}

/// Weighing only the all-atom block gives the USR scores: the block is USR.
#[test]
fn usrcat_search_with_shape_only_weights_scores_as_usr() {
    let dir = TempDir::new().unwrap();
    let (usr_csv, usrcat_csv) = (make_usr_database(&dir), make_usrcat_database(&dir));
    let parse = |text: &str| -> Vec<f64> {
        select_column(text, "Score")
            .iter()
            .map(|score| score.parse().unwrap())
            .collect()
    };

    let usr = run("usr", &["search", &usr_csv, &usr_csv]);
    let outcome = run(
        "usrcat",
        &["search", &usrcat_csv, &usrcat_csv, "--weights", "1,0,0,0,0"],
    );

    assert_eq!(outcome.code, 0);
    assert_close(&parse(&outcome.stdout), &parse(&usr.stdout), 1e-14, 0.0);
}

#[test]
fn usrcat_search_weights_change_the_scores() {
    let dir = TempDir::new().unwrap();
    let database = make_usrcat_database(&dir);
    let score = |options: &[&str]| {
        let mut args = vec!["search", &database, &database];
        args.extend(options);
        let outcome = run("usrcat", &args);
        assert_eq!(outcome.code, 0, "{}", outcome.stderr);
        select_column(&outcome.stdout, "Score")
    };

    assert_eq!(score(&["-w", "1,1,1,1,1"]), score(&[]));
    assert_ne!(score(&["-w", "1,0.5,0.5,1,1"]), score(&[]));
}

#[rstest]
#[case::not_numbers(
    "1,a",
    "error: --weights must be numbers separated by commas, such as 1,0.5,0.5,1,1, not \
     '1,a'\n"
)]
#[case::too_few(
    "1,1",
    "error: weights must hold one weight per block of 12 moments, 5 in all, not 2\n"
)]
#[case::all_zero(
    "0,0,0,0,0",
    "error: weights must not all be zero, not [0.0, 0.0, 0.0, 0.0, 0.0]\n"
)]
#[case::empty(
    "",
    "error: --weights must be numbers separated by commas, such as 1,0.5,0.5,1,1, not ''\n"
)]
#[case::trailing_comma(
    "1,2,",
    "error: --weights must be numbers separated by commas, such as 1,0.5,0.5,1,1, not \
     '1,2,'\n"
)]
#[case::nan(
    "nan,1,1,1,1",
    "error: weights must be finite and non-negative, not [nan, 1.0, 1.0, 1.0, 1.0]\n"
)]
#[case::infinite(
    "1,inf,1,1,1",
    "error: weights must be finite and non-negative, not [1.0, inf, 1.0, 1.0, 1.0]\n"
)]
#[case::negative(
    "-1,1,1,1,1",
    "error: weights must be finite and non-negative, not [-1.0, 1.0, 1.0, 1.0, 1.0]\n"
)]
fn usrcat_search_refuses_invalid_weights(#[case] weights: &str, #[case] message: &str) {
    let dir = TempDir::new().unwrap();
    let database = make_usrcat_database(&dir);

    let outcome = run(
        "usrcat",
        &[
            "search",
            &database,
            &database,
            &format!("--weights={weights}"),
        ],
    );

    assert_eq!(outcome.code, 2);
    assert_eq!(outcome.stdout, "");
    assert_eq!(outcome.stderr, message);
}

#[test]
fn usrcat_search_refuses_a_usr_database() {
    let dir = TempDir::new().unwrap();
    let database = make_usr_database(&dir);

    let outcome = run("usrcat", &["search", &drugs_sdf(), &database]);

    assert_eq!(outcome.code, 2);
    assert_eq!(
        outcome.stderr,
        "error: drugs.csv holds the 12 moments of USR, not USRCAT moments: search it with \
         usr search\n"
    );
}

#[test]
fn usrcat_search_of_a_custom_database_needs_a_csv_query() {
    use usr::chem::compile_smarts;
    use usr::molecule::{MomentOptions, get_usrcat_moment_table, read_molecules};

    let dir = TempDir::new().unwrap();
    let path = dir.path().join("custom.csv");
    let mols = read_molecules(locate_data("drugs-3d.sdf"), true).unwrap();
    let types = compile_smarts(&["[#7]", "[#8]"]).unwrap();
    let table = get_usrcat_moment_table(mols, &MomentOptions::default(), &types).unwrap();
    usr::io::write_moment_table(&table, std::fs::File::create(&path).unwrap()).unwrap();
    let path = path.display().to_string();

    let from_sdf = run("usrcat", &["search", &drugs_sdf(), &path]);
    let from_csv = run(
        "usrcat",
        &["search", &path, &path, "-n", "1", "-w", "1,2,2"],
    );

    assert_eq!(from_sdf.code, 2);
    assert_eq!(
        from_sdf.stderr,
        "error: custom.csv holds 36 moments per row, not the 60 of USRCAT: pass a moments \
         CSV with 36 moments as the query\n"
    );
    assert_eq!(from_csv.code, 0);
    assert!(
        select_column(&from_csv.stdout, "Score")
            .iter()
            .all(|score| score == "1.0")
    );
}

#[test]
fn usrcat_search_weights_may_hold_spaces() {
    let dir = TempDir::new().unwrap();
    let database = make_usrcat_database(&dir);

    let spaced = run(
        "usrcat",
        &["search", &database, &database, "-w", " 1 , 1 , 1 , 1 , 1 "],
    );
    let plain = run("usrcat", &["search", &database, &database]);

    assert_eq!(spaced.code, 0);
    assert_eq!(spaced.stdout, plain.stdout);
}

/// Measured in the Python package: the query's moments were calculated before the
/// weights were checked. The Python test replaces `read_molecules` with a function
/// that fails; here the query is an SD file that would log a warning if it were read.
#[test]
fn usrcat_search_checks_weights_before_reading_an_sd_query() {
    let dir = TempDir::new().unwrap();
    let database = make_usrcat_database(&dir);
    let query = dir.path().join("unreadable.sdf");
    std::fs::write(&query, common::UNREADABLE_RECORD.to_owned() + "$$$$\n").unwrap();

    let outcome = run(
        "usrcat",
        &[
            "search",
            &query.display().to_string(),
            &database,
            "-w",
            "1,1",
        ],
    );

    assert_eq!(outcome.code, 2);
    assert_eq!(
        outcome.stderr,
        "error: weights must hold one weight per block of 12 moments, 5 in all, not 2\n"
    );
}

/// New in the port, end to end: `generate` then `search` give the Python package's
/// moments and hits, which `tools/make_reference.py` wrote with the same commands'
/// library calls. Tolerances as in `reference.rs`.
#[rstest]
#[case::usr("usr", "usr.csv", "hits-usr.csv", None)]
#[case::usrcat("usrcat", "usrcat.csv", "hits-usrcat.csv", None)]
#[case::usrcat_weighted(
    "usrcat",
    "usrcat.csv",
    "hits-usrcat-readme.csv",
    Some("1,0.25,0.25,1,1")
)]
fn generate_and_search_agree_with_the_python_package(
    #[case] name: &str,
    #[case] moments: &str,
    #[case] hits: &str,
    #[case] weights: Option<&str>,
) {
    let dir = TempDir::new().unwrap();
    let database = generate_database(&dir, name, "drugs.csv", &[]);
    let mut args = vec!["search".to_owned(), drugs_sdf(), database.clone()];
    if let Some(weights) = weights {
        args.extend(["--weights".to_owned(), weights.to_owned()]);
    }

    let outcome = run(name, &args);

    assert_eq!(outcome.code, 0, "{}", outcome.stderr);
    let table = usr::io::read_moment_table(std::fs::File::open(&database).unwrap()).unwrap();
    let expected = usr::io::read_moment_table(read_reference_text(moments).as_bytes()).unwrap();
    assert_eq!(table.titles(), expected.titles());
    assert_close(table.moments(), expected.moments(), 1e-9, 1e-5);
    let actual: Vec<HitRow> = parse_hits(&outcome.stdout);
    let expected: Vec<HitRow> = common::read_reference_hits(hits);
    let keys = |rows: &[HitRow]| -> Vec<(String, String)> {
        rows.iter()
            .map(|row| (row.0.clone(), row.2.clone()))
            .collect()
    };
    let scores = |rows: &[HitRow]| -> Vec<f64> { rows.iter().map(|row| row.4).collect() };
    assert_eq!(keys(&actual), keys(&expected));
    assert_close(&scores(&actual), &scores(&expected), 1e-9, 1e-5 / 12.0);
}
