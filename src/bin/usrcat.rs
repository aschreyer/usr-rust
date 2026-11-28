//! The `usrcat` command line: USRCAT moments and shape and pharmacophore search. See
//! `usrcat --help`.

fn main() -> std::process::ExitCode {
    usr::cli::run(usr::cli::Descriptor::Usrcat)
}
