//! Assemble the residual, its derivatives and the heat flows in one pass.
//! An accepted trial is the next Newton iterate. Its flows also provide the
//! final report, including reactions at nodes with prescribed temperatures.
use super::{linear::Method, Flow, NodeResult, Solution, Solver, State, Step};
use crate::cooler::cooling_curve;
use crate::sum::CompensatedSum;
use anyhow::{ensure, Result};
use nalgebra::{DMatrix, DVector};
use std::collections::BTreeMap;

#[derive(Default, Clone, Copy)]
struct Balance {
    load: CompensatedSum,
    largest_flow: f64,
    removed: f64,
    removed_low: f64,
    stored: f64,
}

impl Balance {
    fn add_flow(&mut self, q: f64) {
        self.load.add(q);
        self.largest_flow = self.largest_flow.max(q.abs());
    }

    fn residual(self) -> f64 {
        let mut sum = self.load;
        sum.add(-self.removed);
        sum.add(-self.removed_low);
        sum.add(-self.stored);
        sum.total()
    }
}

pub(super) struct Equations {
    method: Method,
    residual: DVector<f64>,
    jacobian: DMatrix<f64>,
    nodes: Vec<Balance>,
    // Edge order, followed by the port order of each condensed solid.
    flows: Vec<f64>,
    port_sums: Vec<CompensatedSum>,
}

impl Equations {
    pub(super) fn new(model: &Solver) -> Self {
        let n = model.unknowns;
        let ports = model.blocks.iter().map(|b| b.ports.len()).sum::<usize>();
        let max_ports = model
            .blocks
            .iter()
            .map(|b| b.ports.len())
            .max()
            .unwrap_or(0);
        Self {
            method: Method::for_model(model),
            residual: DVector::zeros(n),
            jacobian: DMatrix::zeros(n, n),
            nodes: vec![Balance::default(); model.nodes.len()],
            flows: vec![0.; model.edges.len() + ports],
            port_sums: vec![CompensatedSum::default(); max_ports],
        }
    }

    pub(super) fn evaluate(
        &mut self,
        model: &Solver,
        state: &State,
        step: Option<Step>,
    ) -> Result<f64> {
        let (t, powers) = (&state.t, &state.powers);
        let low = &state.low_k;
        let n = model.unknowns;
        let j = &mut self.jacobian;
        j.fill(0.);
        let nodes = &mut self.nodes;
        for (i, (node, balance)) in model.nodes.iter().zip(nodes.iter_mut()).enumerate() {
            *balance = Balance {
                load: CompensatedSum::new(node.power_w),
                ..Balance::default()
            };
            if i >= n {
                continue;
            }
            if let Some(curve) = &node.cooler {
                let (cooling, slope) = cooling_curve(curve, t[i], low[i]);
                (balance.removed, balance.removed_low) = cooling;
                j[(i, i)] = slope;
            }
            if let Some(step) = step {
                let capacity = node.capacity_j_per_k.as_ref().expect("validated transient");
                let (q, slope) =
                    capacity.storage(step.old[i], t[i], step.old_low[i], state.low_k[i]);
                balance.stored = q / step.dt;
                j[(i, i)] += slope / step.dt;
            }
        }
        for (pair, map) in &model.cooler_maps {
            let (cooling, slopes) = map.evaluate(pair.map(|i| t[i]), pair.map(|i| low[i]));
            for (k, &i) in pair.iter().enumerate() {
                (nodes[i].removed, nodes[i].removed_low) = cooling[k];
                j[(i, pair[0])] += slopes[k][0];
                j[(i, pair[1])] += slopes[k][1];
            }
        }

        let (edges, mut ports) = self.flows.split_at_mut(model.edges.len());
        for (edge, flow) in model.edges.iter().zip(edges) {
            let (a, b) = (edge.a, edge.b);
            let (q, da, db) = edge.law.evaluate(t[a], t[b]);
            // Apply the endpoint derivatives only to the remainders. The
            // law still integrates the full interval between the two nodes.
            let q = q + (da * low[a] - db * low[b]);
            *flow = q;
            nodes[a].add_flow(-q);
            nodes[b].add_flow(q);
            // Pairwise elimination reconstructs the internal part of each
            // diagonal from the active links at each elimination step.
            if a < n && (b >= n || self.method == Method::General) {
                j[(a, a)] += da;
            }
            if b < n && (a >= n || self.method == Method::General) {
                j[(b, b)] += db;
            }
            if a < n && b < n {
                j[(a, b)] -= db;
                j[(b, a)] -= da;
            }
        }
        for block in &model.blocks {
            let (flux, rest) = ports.split_at_mut(block.ports.len());
            ports = rest;
            let b = block.reference;
            let ref_slope = block.slope(t[b]);
            let sums = &mut self.port_sums[..flux.len()];
            sums.fill(CompensatedSum::default());
            // A column uses a single conductivity integral and slope.
            for (k, &c) in block.ports.iter().enumerate() {
                let potential = block
                    .material
                    .as_ref()
                    .map_or_else(|| t[c] - t[b], |m| m.integrate(t[b], t[c]));
                let slope = block.slope(t[c]);
                let potential = potential + (slope * low[c] - ref_slope * low[b]);
                for (i, &a) in block.ports.iter().enumerate() {
                    let g = block.g[(i, k)];
                    sums[i].add(g * potential);
                    if a < n && c < n {
                        j[(a, c)] += g * slope;
                    }
                    if b < n {
                        j[(b, b)] += g * ref_slope;
                        if a < n {
                            j[(a, b)] -= g * ref_slope;
                        }
                        if c < n {
                            j[(b, c)] -= g * slope;
                        }
                    }
                }
            }
            for ((&a, flow), &sum) in block.ports.iter().zip(flux).zip(sums.iter()) {
                let q = sum.total();
                *flow = q;
                nodes[a].add_flow(-q);
                nodes[b].add_flow(q);
            }
        }

        // In a T(Q) cell the independent variables are the two loads.
        // Apply the chain rule and the watt-for-watt refrigeration term.
        for (m, ([a, b], map)) in model.load_maps.iter().enumerate() {
            [nodes[*a].removed, nodes[*b].removed] = powers[m];
            [nodes[*a].removed_low, nodes[*b].removed_low] = state.low_w[m];
            let [[aa, ab], [ba, bb]] = map.slopes(powers[m], state.low_w[m]);
            for i in 0..n {
                let (x, y) = (j[(i, *a)], j[(i, *b)]);
                j[(i, *a)] = x * aa + y * ba;
                j[(i, *b)] = x * ab + y * bb;
            }
            j[(*a, *a)] += 1.;
            j[(*b, *b)] += 1.;
        }
        let mut norm = 0.0_f64;
        for (r, node) in self.residual.iter_mut().zip(nodes) {
            *r = -node.residual();
            ensure!(r.is_finite(), "nonfinite thermal residual");
            norm = norm.max(r.abs());
        }
        Ok(norm)
    }

    pub(super) fn worst_node(&self) -> usize {
        self.residual.iamax()
    }

    /// Factorization consumes the Jacobian. The residual and heat flows
    /// remain valid for the current state.
    pub(super) fn solve(&mut self, delta: &mut DVector<f64>, low: &mut [f64]) -> bool {
        self.method
            .solve(&mut self.jacobian, &self.residual, delta, low)
    }

    /// Restore the Jacobian after a singular factorization. A temporary
    /// slope at 0 K gives the line search a direction to try.
    pub(super) fn solve_from_zero(
        &mut self,
        model: &Solver,
        state: &State,
        step: Option<Step>,
        delta: &mut DVector<f64>,
        low: &mut [f64],
    ) -> Result<bool> {
        let mut zero_nodes = (0..model.unknowns)
            .filter(|&i| state.t[i] == 0. && !model.load_stage[i])
            .peekable();
        if zero_nodes.peek().is_none() {
            return Ok(false);
        }
        let norm = self.evaluate(model, state, step)?;
        let slope = norm / state.t.iter().copied().fold(1., f64::max);
        for i in zero_nodes {
            let d = &mut self.jacobian[(i, i)];
            *d += slope.max(d.abs() * f64::EPSILON * 8.);
        }
        Ok(self.solve(delta, low))
    }

    /// An absolute tolerance can exceed the entire heat flow at a node.
    /// Try a smaller residual if fewer than about half the significant
    /// digits of the local balance agree. This is not a new failure limit.
    pub(super) fn needs_refinement(&self, model: &Solver) -> bool {
        self.residual.iter().enumerate().any(|(i, r)| {
            let b = &self.nodes[i];
            let scale = b
                .largest_flow
                .max(model.nodes[i].power_w.abs())
                .max(b.removed.abs())
                .max(b.stored.abs());
            r.abs() > f64::EPSILON.sqrt() * scale
        })
    }

    pub(super) fn report(
        &self,
        model: &Solver,
        t: &[f64],
        time_s: Option<f64>,
        iterations: usize,
    ) -> Result<Solution> {
        let mut links = BTreeMap::new();
        let mut flows = self.flows.iter().copied();
        let mut insert = |name: String, a: usize, b: usize| -> Result<()> {
            let heat_w = flows.next().expect("one flow per edge and port");
            ensure!(heat_w.is_finite(), "nonfinite heat flow in {name}");
            links.insert(
                name,
                Flow {
                    from: model.nodes[a].name.clone(),
                    to: model.nodes[b].name.clone(),
                    heat_w,
                },
            );
            Ok(())
        };
        for edge in &model.edges {
            insert(edge.name.clone(), edge.a, edge.b)?;
        }
        for block in &model.blocks {
            for (i, &a) in block.ports.iter().enumerate() {
                insert(format!("{}[{i}]", block.name), a, block.reference)?;
            }
        }

        let mut nodes = BTreeMap::new();
        let (max_residual_w, imbalance_w) = self.node_results(model, t, |name, result| {
            nodes.insert(name.to_owned(), result);
        })?;
        Ok(Solution {
            nodes,
            links,
            iterations,
            max_residual_w,
            imbalance_w,
            time_s,
        })
    }

    pub(super) fn check_step(&self, model: &Solver, t: &[f64]) -> Result<()> {
        ensure!(
            self.flows.iter().all(|q| q.is_finite()),
            "nonfinite heat flow"
        );
        self.node_results(model, t, |_, _| {})?;
        Ok(())
    }

    fn node_results(
        &self,
        model: &Solver,
        t: &[f64],
        mut record: impl FnMut(&str, NodeResult),
    ) -> Result<(f64, f64)> {
        let mut imbalance = CompensatedSum::default();
        let mut max_residual_w = 0.0_f64;
        for (i, (node, balance)) in model.nodes.iter().zip(&self.nodes).enumerate() {
            let (load_w, load_low) = balance.load.parts();
            ensure!(load_w.is_finite(), "nonfinite balance for {}", node.name);
            let (removed_w, removed_low, residual_w) = if i < model.unknowns {
                (balance.removed, balance.removed_low, -self.residual[i])
            } else {
                (load_w, load_low, 0.)
            };
            max_residual_w = max_residual_w.max(residual_w.abs());
            imbalance.add(node.power_w);
            imbalance.add(-removed_w);
            imbalance.add(-removed_low);
            imbalance.add(-balance.stored);
            record(
                &node.name,
                NodeResult {
                    temperature_k: t[i],
                    applied_w: node.power_w,
                    load_w,
                    removed_w,
                    stored_w: balance.stored,
                    residual_w,
                },
            );
        }
        let imbalance_w = imbalance.total();
        ensure!(imbalance_w.is_finite(), "nonfinite network imbalance");
        Ok((max_residual_w, imbalance_w))
    }
}
