//! Calculate a steady heat balance for each combination of specified inputs.
//! Each result contains the inputs and a solution or an error.
use crate::{network::SteadyCases, Network, Solution};
use anyhow::{bail, ensure, Context, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::Number;
use std::collections::{BTreeMap, HashSet};

use crate::path;
pub use crate::path::Selector;

/// A list of values for one numeric field of the network.
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Axis {
    pub name: String,
    pub path: Vec<Selector>,
    pub values: Vec<Number>,
}

/// A network and the parameters to change in the study.
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Sweep {
    pub network: Network,
    pub axes: Vec<Axis>,
}

#[derive(Debug, Serialize)]
#[serde(untagged)]
pub enum Outcome {
    Solved { solution: Solution },
    Failed { error: String },
}

impl Outcome {
    fn new(result: Result<Solution>) -> Self {
        match result {
            Ok(solution) => Self::Solved { solution },
            Err(e) => Self::Failed {
                error: format!("{e:#}"),
            },
        }
    }
    pub fn solution(&self) -> Option<&Solution> {
        match self {
            Self::Solved { solution } => Some(solution),
            Self::Failed { .. } => None,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct Case {
    pub index: usize,
    pub inputs: BTreeMap<String, Number>,
    #[serde(flatten)]
    pub outcome: Outcome,
}

#[derive(Debug, Serialize)]
pub struct Report {
    pub nominal: Outcome,
    pub cases: Vec<Case>,
    pub solved: usize,
    pub failed: usize,
}

impl Sweep {
    /// Calculate the nominal result and all combinations of the axis values.
    /// The last axis changes fastest. If a parameter path is incorrect, the study stops.
    /// If only a case has an error, the report keeps its inputs and diagnostic.
    pub fn run(&self) -> Result<Report> {
        ensure!(!self.axes.is_empty(), "provide one or more parameter axes");
        let template = serde_json::to_value(&self.network)?;
        let mut seen = HashSet::new();
        let mut targets = HashSet::new();
        let mut paths = Vec::new();
        let mut count = 1usize;
        for axis in &self.axes {
            let name = &axis.name;
            ensure!(
                !name.trim().is_empty() && seen.insert(name),
                "empty or duplicate axis name '{name}'"
            );
            ensure!(!axis.values.is_empty(), "no values for axis '{name}'");
            count = count
                .checked_mul(axis.values.len())
                .context("parameter grid is too large")?;
            let (path, _) =
                path::resolve(&template, &axis.path).with_context(|| format!("axis '{name}'"))?;
            ensure!(
                targets.insert(path.clone()),
                "duplicate target for axis '{name}'"
            );
            paths.push(path);
        }
        if count > (isize::MAX as usize) / std::mem::size_of::<Case>() {
            bail!("parameter grid is too large");
        }
        let cases = (0..count)
            .into_par_iter()
            // Bound the number of expensive model preparations while leaving
            // enough batches to balance cases with different iteration counts.
            .with_min_len(count.div_ceil(4 * rayon::current_num_threads()))
            .map_init(
                || {
                    (
                        template.clone(),
                        SteadyCases::new(&self.network, paths.iter().map(Vec::as_slice)),
                    )
                },
                |(model, worker), index| {
                    let mut code = index;
                    let mut inputs = BTreeMap::new();
                    for (axis, path) in self.axes.iter().zip(&paths).rev() {
                        let n = axis.values.len();
                        let value = &axis.values[code % n];
                        code /= n;
                        inputs.insert(axis.name.clone(), value.clone());
                        path::set(model, path, value.clone());
                    }
                    let outcome = Outcome::new(worker.solve(model));
                    Case {
                        index,
                        inputs,
                        outcome,
                    }
                },
            )
            .collect::<Vec<_>>();
        let solved = cases
            .iter()
            .filter(|row| row.outcome.solution().is_some())
            .count();
        let nominal = Outcome::new(self.network.solve());
        Ok(Report {
            nominal,
            cases,
            solved,
            failed: count - solved,
        })
    }
}
