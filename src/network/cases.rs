//! Reuse topology and work arrays for independent steady calculations.
use super::{Network, Solution, Solver, SolverOptions, State, Workspace};
use crate::{path::Selector, Law};
use anyhow::{Context, Result};
use serde::Deserialize;
use serde_json::Value;

/// One worker owns its solver. Each input supplies all variable fields,
/// including those that failed validation in a previous case.
pub(crate) struct SteadyCases {
    prepared: Option<Prepared>,
}

struct Prepared {
    solver: Solver,
    options: SolverOptions,
    buffers: Option<(State, Workspace)>,
    // Original index in the input and index after sorting the free nodes.
    powers: Vec<(usize, usize)>,
    laws: Vec<usize>,
}

impl SteadyCases {
    pub(crate) fn new<'a>(
        network: &Network,
        paths: impl IntoIterator<Item = &'a [Selector]>,
    ) -> Self {
        Self {
            prepared: Prepared::new(network, paths),
        }
    }

    pub(crate) fn solve(&mut self, input: &Value) -> Result<Solution> {
        if let Some(p) = &mut self.prepared {
            if p.update(input)? {
                return p.solver.solve_in(p.options, &mut p.buffers);
            }
        }
        Network::deserialize(input)
            .context("invalid case input")?
            .solve()
    }
}

impl Prepared {
    fn new<'a>(network: &Network, paths: impl IntoIterator<Item = &'a [Selector]>) -> Option<Self> {
        use Selector::{Index, Key};
        let mut nodes = Vec::new();
        let mut laws = Vec::new();
        for path in paths {
            match path {
                [Key(group), Index(i), Key(field)] if group == "nodes" && field == "power_w" => {
                    nodes.push(*i)
                }
                [Key(group), Index(i), Key(field), ..] if group == "links" && field == "law" => {
                    laws.push(*i)
                }
                _ => return None,
            }
        }
        // The nominal input can be invalid while individual cases are valid.
        let solver = network.compile().ok()?;
        let mut powers = Vec::with_capacity(nodes.len());
        for i in nodes {
            let j = solver
                .nodes
                .iter()
                .position(|n| n.name == network.nodes[i].name)?;
            powers.push((i, j));
        }
        // Several parameters can affect the same law. Validate it once,
        // after all changes, in the same order as a full compilation.
        laws.sort_unstable();
        laws.dedup();
        Some(Self {
            buffers: None,
            solver,
            options: network.options.unwrap_or_default(),
            powers,
            laws,
        })
    }

    fn update(&mut self, input: &Value) -> Result<bool> {
        for &(i, j) in &self.powers {
            self.solver.nodes[j].power_w = input["nodes"][i]["power_w"]
                .as_f64()
                .context("invalid power")?;
        }
        // Compilation inserts the explicit links in input order, followed
        // by any edges from enclosures. Only explicit links can change here.
        for &i in &self.laws {
            let edge = &mut self.solver.edges[i];
            let law = Law::deserialize(&input["links"][i]["law"]).context("invalid case input")?;
            let next = law
                .compile()
                .with_context(|| format!("link {}", edge.name))?;
            if next.limits() != edge.law.limits() {
                // Recompute all intersections of material and cooler ranges.
                return Ok(false);
            }
            if next.active() != edge.law.active() {
                self.solver.disconnected.take();
            }
            edge.law = next;
        }
        Ok(true)
    }
}
