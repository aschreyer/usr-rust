//! USR and USRCAT moments of coordinates you bring, without chemistry: this example
//! builds with `default-features = false`. The README shows it; run it with
//! `cargo run --example coordinates --no-default-features`.

use usr::moments::{AtomSubsets, calc_usr_moments, calc_usrcat_moments};
use usr::similarity::calc_usr_sim;

fn main() -> Result<(), usr::Error> {
    let line = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ];
    let usr = calc_usr_moments(&line)?; // [f64; 12]

    // Atom subsets of your own replace the SMARTS types: one block of 12 each.
    let subsets = AtomSubsets::new(vec![vec![0], vec![2, 3]], line.len())?;
    let usrcat = calc_usrcat_moments(&line, &subsets)?; // 36 moments
    assert_eq!(usrcat[..12], usr);

    println!("{usr:?}");
    println!("self-similarity {}", calc_usr_sim(&usr, &usr)?);
    Ok(())
}
