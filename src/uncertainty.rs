//! Propagate uncertain inputs through a holdmydewar calculation.
//!
//! Use [`Study::run`] for an ensemble. Select input and output fields with
//! the same paths as a [parameter sweep](crate::sweep). Statistics use the
//! cases in which all selected results are available. Examine [`Report::failed`]
//! before you use the statistics.
//!
//! ```
//! use holdmydewar::uncertainty::Study;
//! let input = std::fs::read_to_string("examples/uncertainty.json")?;
//! let study: Study = serde_json::from_str(&input)?;
//! let report = study.run()?;
//! assert_eq!(report.failed, 0);
//! assert!((report.outputs["heater_k"].mean - 6.).abs() < 0.001);
//! # Ok::<(), anyhow::Error>(())
//! ```
use crate::{contact, coupled, mesh, query, rays, Network};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

mod evaluate;
mod sampling;
mod statistics;
pub use crate::path::Selector;
pub use sampling::{Distribution, GaussianCopula, Method};

/// A single calculation. Paths start at the input of the selected command.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Model {
    Solve(Network),
    Transient(query::Transient),
    Material(query::MaterialQuery),
    Field(query::FieldQuery),
    Reduce(mesh::Mesh),
    Contacts(contact::Study),
    Coupled(coupled::Study),
    Trace(rays::Trace),
    Exchange(rays::Exchange),
}

/// Apply the draw to each original target value independently.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Mode {
    /// Replace the original value.
    #[default]
    Set,
    /// Multiply the original value by a common factor.
    Scale,
    /// Add the same amount to each value.
    Offset,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Parameter {
    pub name: String,
    pub path: Vec<Selector>,
    /// Additional fields that use the same draw.
    #[serde(default)]
    pub also: Vec<Vec<Selector>>,
    #[serde(default)]
    pub mode: Mode,
    pub distribution: Distribution,
}

/// Numeric result to record, with optional inclusive limits in the same units.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Output {
    pub name: String,
    pub path: Vec<Selector>,
    pub lower: Option<f64>,
    pub upper: Option<f64>,
}

fn one() -> usize {
    1
}
fn default_quantiles() -> Vec<f64> {
    vec![0.05, 0.5, 0.95]
}

/// A nominal model with independent or correlated random parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Study {
    pub model: Model,
    pub parameters: Vec<Parameter>,
    pub outputs: Vec<Output>,
    /// Optional dependence among a named subset of the parameters.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gaussian_copula: Option<GaussianCopula>,
    /// Total count across all replicates, excluding the nominal calculation.
    pub samples: usize,
    #[serde(default)]
    pub method: Method,
    #[serde(default)]
    pub seed: u64,
    /// Number of independent, equally sized designs.
    #[serde(default = "one")]
    pub replicates: usize,
    #[serde(default = "default_quantiles")]
    pub quantiles: Vec<f64>,
    #[serde(default)]
    pub include_samples: bool,
}

const FAILURE_EXAMPLES: usize = 8;

pub type Values = BTreeMap<String, f64>;

#[derive(Debug, Serialize)]
#[serde(untagged)]
pub enum Outcome {
    Solved { outputs: Values },
    Failed { error: String },
}

#[derive(Debug, Serialize)]
pub struct Case {
    pub index: usize,
    pub inputs: Values,
    #[serde(flatten)]
    pub outcome: Outcome,
}

#[derive(Debug, Serialize)]
pub struct Extremum {
    pub value: f64,
    pub index: usize,
    pub inputs: Values,
}

#[derive(Debug, Serialize)]
pub struct Quantile {
    pub probability: f64,
    pub value: f64,
}

#[derive(Debug, Serialize)]
pub struct Correlation {
    pub pearson: Option<f64>,
    pub spearman: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct Limits {
    pub within: usize,
    /// Fraction of solved cases that meet the limits.
    pub fraction_within: Option<f64>,
    /// Sampling standard error of the fraction, when estimable.
    pub fraction_se: Option<f64>,
    /// Fractions of all cases when none or all of the failures meet the limits.
    pub fraction_range: [f64; 2],
}

/// Descriptive statistics for one result, conditional on successful solutions.
#[derive(Debug, Serialize)]
pub struct Summary {
    pub mean: f64,
    /// Sample standard deviation, with denominator n - 1.
    pub std_dev: Option<f64>,
    /// Standard error of the mean, when independent estimates are available.
    pub mean_se: Option<f64>,
    pub min: Extremum,
    pub max: Extremum,
    pub quantiles: Vec<Quantile>,
    pub correlations: BTreeMap<String, Correlation>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limits: Option<Limits>,
}

#[derive(Debug, Serialize)]
pub struct Report {
    pub method: Method,
    pub seed: u64,
    pub samples: usize,
    pub replicates: usize,
    pub solved: usize,
    pub failed: usize,
    pub nominal: Outcome,
    /// Empty if no sample has a complete set of results.
    pub outputs: BTreeMap<String, Summary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub joint_limits: Option<Limits>,
    /// The first eight failed cases in sample order.
    pub failures: Vec<Case>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cases: Option<Vec<Case>>,
}
