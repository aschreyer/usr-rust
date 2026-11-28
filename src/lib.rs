//! USR: Ultrafast Shape Recognition moments and similarity search.
#![cfg_attr(docsrs, feature(doc_cfg))]

pub mod error;
pub mod io;
pub mod moments;
pub mod search;
pub mod similarity;

pub use error::{Error, Result};
