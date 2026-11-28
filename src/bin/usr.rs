//! The `usr` command line: USR moments and shape search. See `usr --help`.

fn main() -> std::process::ExitCode {
    usr::cli::run(usr::cli::Descriptor::Usr)
}
