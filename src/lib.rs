//! USR: Ultrafast Shape Recognition moments and similarity search.
#![cfg_attr(docsrs, feature(doc_cfg))]

#[cfg(feature = "cosmolkit")]
#[cfg_attr(docsrs, doc(cfg(feature = "cosmolkit")))]
pub mod chem;
#[cfg(feature = "cli")]
#[doc(hidden)]
pub mod cli;
pub mod error;
pub mod io;
#[cfg(feature = "cosmolkit")]
#[cfg_attr(docsrs, doc(cfg(feature = "cosmolkit")))]
pub mod molecule;
pub mod moments;
pub mod search;
pub mod similarity;

#[cfg(feature = "cosmolkit")]
#[cfg_attr(docsrs, doc(cfg(feature = "cosmolkit")))]
pub use cosmolkit;
pub use error::{Error, Result};
