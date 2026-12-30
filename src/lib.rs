//! Calculate heat loads and temperatures in a cryostat.
//!
//! *“I can get another kelvin out of this.”*
//!
//! Start with the part that must stay cold. Identify its heat sources
//! and the path that carries heat to the cryocooler.
//! In a [`Network`], each [`Node`] has one temperature.
//! A [`Link`] describes the heat transfer between two nodes.
//!
//! Use [`Network::solve`] for the steady state and [`Solver::transient`]
//! for a cooldown. If the temperature varies across a part, use a
//! [finite element mesh](mesh::Mesh) for that part. Use [`rays`] for
//! radiation between surfaces at uniform temperatures. Use [`coupled`]
//! when the temperature varies across a surface.
//!
//! All quantities use SI units. A positive link power flows from `from` to `to`.
//! A positive node load supplies heat to the node.
//!
//! # Calculate the heat load on a bath
//!
//! A bar with a conductance of 0.1 W/K connects a warm end at 44 K to a bath
//! at 4 K. The bath must remove 4 W.
//!
//! ```
//! use holdmydewar::Network;
//!
//! let input = std::fs::read_to_string("examples/conduction.json")?;
//! let network: Network = serde_json::from_str(&input)?;
//! let result = network.solve()?;
//! assert!((result.nodes["bath"].load_w - 4.0).abs() < 1e-10);
//! # Ok::<(), anyhow::Error>(())
//! ```
mod cooler;
mod law;
mod material;
pub mod mesh;
mod network;
mod path;
pub mod query;
mod radiation;
pub mod rays;
mod sum;
pub mod sweep;
pub mod uncertainty;

pub use cooler::{CoolerMap, LoadMap};
pub use law::{ContactTemperature, Geometry, Law, SIGMA};
pub use material::Material;
pub use mesh::contact;
pub use mesh::contact::coupled;
pub use network::{
    Capacity, Flow, Link, Network, Node, NodeResult, Response, Solution, Solver, SolverOptions,
};
pub use radiation::{Enclosure, Surface};

use anyhow::{ensure, Result};

fn positive(name: &str, value: f64) -> Result<()> {
    ensure!(
        value.is_finite() && value > 0.,
        "{name} must be positive and finite, got {value}"
    );
    Ok(())
}

fn nonnegative(name: &str, value: f64) -> Result<()> {
    ensure!(
        value.is_finite() && value >= 0.,
        "{name} must be nonnegative and finite, got {value}"
    );
    Ok(())
}

fn fraction(name: &str, value: f64) -> Result<()> {
    ensure!(
        (0.0..=1.).contains(&value),
        "{name} must be in [0,1], got {value}"
    );
    Ok(())
}
