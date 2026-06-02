//! `ratatui-spectral-dashboard` — spectral graph analysis in your terminal.
//!
//! This crate provides:
//! - [`spectral`] module: full spectral graph analysis (Fiedler, Cheeger,
//!   communities, effective resistance)
//! - [`dashboard`] module: Ratatui widgets that render probe data as a
//!   live terminal dashboard
//!
//! # Example
//!
//! ```rust,no_run
//! use ratatui_spectral_dashboard::{
//!     spectral::{barbell, SpectralProbe},
//!     dashboard::SpectralDashboard,
//! };
//!
//! let adj = barbell(5, 3);
//! let probe = SpectralProbe::from_adjacency(adj);
//! let dashboard = SpectralDashboard::new(&probe);
//! ```

pub mod dashboard;
pub mod spectral;
