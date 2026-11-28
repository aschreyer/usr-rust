//! Screen the six 3D drugs of `tests/data/drugs-3d.sdf` with a naproxen conformer, by
//! shape (USR) and by shape and pharmacophore (USRCAT). The README shows this program
//! and its output; run it with `cargo run --example screen`.

use std::num::NonZeroUsize;

use usr::chem::{compile_smarts, get_pharmacophore_subsets, get_usrcat_atom_types};
use usr::cosmolkit::{EmbedParams, Molecule};
use usr::molecule::{
    MomentOptions, Typing, get_usr_moment_table, get_usrcat_moment_table, get_usrcat_moments,
    read_molecules,
};
use usr::search::{ScreenOptions, screen};
use usr::similarity::{Weights, calc_usrcat_sim};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let sdf = "tests/data/drugs-3d.sdf";
    let options = MomentOptions::default();

    // One seeded conformer of naproxen, embedded with ETKDGv3 (cosmolkit's
    // `conformer` feature), and named.
    let mut params = EmbedParams::etkdg_v3();
    params.random_seed = 42;
    let naproxen = Molecule::from_smiles("COc1ccc2cc(ccc2c1)[C@H](C)C(=O)O")?
        .with_hydrogens()?
        .with_3d_conformers_with_params(1, &params)?
        .to_builder()
        .with_name("naproxen".to_owned())
        .build()?;

    // USR: shape alone.
    let database = get_usr_moment_table(read_molecules(sdf, true)?, &options)?;
    let query = get_usr_moment_table([&naproxen], &options)?;
    let top = ScreenOptions {
        top: NonZeroUsize::new(3),
        ..Default::default()
    };
    for hit in screen(&query, &database, top)? {
        println!("{:<12} {:.3}", hit.title, hit.score);
    }

    // USRCAT: one weight per block, all atoms, hydrophobic, aromatic, acceptor, donor.
    let types = get_usrcat_atom_types();
    let database = get_usrcat_moment_table(read_molecules(sdf, true)?, &options, types)?;
    let query = get_usrcat_moment_table([&naproxen], &options, types)?;
    let weights = Weights::new(vec![1.0, 0.25, 0.25, 1.0, 1.0], database.width())?;
    let options = ScreenOptions {
        top: NonZeroUsize::new(3),
        weights: Some(weights.clone()),
    };
    for hit in screen(&query, &database, options)? {
        println!("{:<12} {:.3}", hit.title, hit.score);
    }

    // The same scores, unsorted: one query conformer against every database row.
    let moments = query.rows().next().expect("one conformer").moments;
    let scores = database
        .rows()
        .map(|row| calc_usrcat_sim(moments, row.moments, &weights))
        .collect::<Result<Vec<_>, _>>()?;
    println!("{scores:.3?}");

    // The atoms of each type, indexed as naproxen without its hydrogens numbers them.
    println!("{:?}", get_pharmacophore_subsets(&naproxen, false, types)?);

    // Custom types: one block of 12 moments per SMARTS, after the all-atom block.
    let custom = compile_smarts(&["[#7,#8]", "[a]"])?;
    let moments = get_usrcat_moments(&naproxen, false, Typing::Smarts(&custom))?;
    println!("{} conformer, {} moments", moments.len(), moments[0].len());

    Ok(())
}
