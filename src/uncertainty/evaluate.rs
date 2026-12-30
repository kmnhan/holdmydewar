use super::{Distribution, Mode, Model, Outcome, Output, Report, Selector, Study, Values};
use crate::{
    contact, coupled, fraction, mesh, network::SteadyCases, path, query, rays, Network, Solution,
};
use anyhow::{bail, ensure, Context, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::{Number, Value};
use std::{
    collections::{BTreeMap, BTreeSet, HashSet},
    path::Path,
};

struct Target {
    path: Vec<Selector>,
    parameter: usize,
    mode: Mode,
    original: f64,
    integer: bool,
}

impl Target {
    fn number(&self, draw: f64) -> Result<Number> {
        let x = match self.mode {
            Mode::Set => draw,
            Mode::Scale => self.original * draw,
            Mode::Offset => self.original + draw,
        };
        if self.integer {
            ensure!(
                x.fract() == 0. && x.abs() < (1_u64 << 53) as f64,
                "expected an exactly representable integer, got {x}"
            );
            Ok(Number::from(x as i64))
        } else {
            Number::from_f64(x).context("nonfinite target value")
        }
    }
}

// Keep only the requested scalars. Steady and transient calculations can
// read the typed result without constructing a JSON tree for every node.
enum Readings {
    Steady(Solution),
    History(BTreeMap<usize, Solution>),
    Other(Value),
}

impl Readings {
    fn other(report: &impl Serialize) -> Result<Self> {
        Ok(Self::Other(serde_json::to_value(report)?))
    }

    fn read(&self, path: &[Selector]) -> Result<f64> {
        let (solution, path) = match self {
            Self::Steady(solution) => (solution, path),
            Self::History(history) => {
                let Some((Selector::Index(index), rest)) = path.split_first() else {
                    bail!("select a time step by index");
                };
                (
                    history.get(index).context("time step outside history")?,
                    rest,
                )
            }
            Self::Other(report) => {
                return path::resolve(report, path)?
                    .1
                    .as_f64()
                    .context("expected a finite number");
            }
        };
        use Selector::Key;
        let x = match path {
            [Key(group), Key(name), Key(field)] if group == "nodes" => {
                let n = solution
                    .nodes
                    .get(name)
                    .with_context(|| format!("unknown node '{name}'"))?;
                match field.as_str() {
                    "temperature_k" => n.temperature_k,
                    "applied_w" => n.applied_w,
                    "load_w" => n.load_w,
                    "removed_w" => n.removed_w,
                    "stored_w" => n.stored_w,
                    "residual_w" => n.residual_w,
                    _ => bail!("unknown node result '{field}'"),
                }
            }
            [Key(group), Key(name), Key(field)] if group == "links" && field == "heat_w" => {
                solution
                    .links
                    .get(name)
                    .with_context(|| format!("unknown link '{name}'"))?
                    .heat_w
            }
            [Key(field)] => match field.as_str() {
                "iterations" => solution.iterations as f64,
                "max_residual_w" => solution.max_residual_w,
                "imbalance_w" => solution.imbalance_w,
                "time_s" => solution.time_s.context("no time in a steady solution")?,
                _ => bail!("unknown numeric result '{field}'"),
            },
            _ => bail!("select a numeric solution field"),
        };
        ensure!(x.is_finite(), "nonfinite result");
        Ok(x)
    }

    fn project(&self, outputs: &[Output], row: &mut [f64]) -> Result<()> {
        for (out, x) in outputs.iter().zip(row) {
            *x = self
                .read(&out.path)
                .with_context(|| format!("output '{}'", out.name))?;
        }
        Ok(())
    }
}

impl Study {
    /// Calculate the nominal solution and propagate uncertainty through the model.
    pub fn run(&self) -> Result<Report> {
        self.run_in(Path::new("."))
    }

    /// Resolve relative STL paths from `base`.
    pub fn run_in(&self, base: &Path) -> Result<Report> {
        self.validate()?;
        // Serializing the typed model exposes numeric defaults and
        // distinguishes integer fields from real values written as integers.
        let Value::Object(wrapper) = serde_json::to_value(&self.model)? else {
            unreachable!("model is an externally tagged enum")
        };
        let (_, template) = wrapper.into_iter().next().context("missing model")?;
        let targets = self.targets(&template)?;
        self.compute(template, targets, base)
    }

    fn validate(&self) -> Result<()> {
        ensure!(!self.parameters.is_empty(), "supply at least one parameter");
        ensure!(!self.outputs.is_empty(), "supply at least one output");
        ensure!(self.samples > 0, "samples must be positive");
        ensure!(
            self.replicates > 0 && self.samples.is_multiple_of(self.replicates),
            "replicates must be positive and divide samples"
        );
        let cells = self
            .outputs
            .len()
            .checked_add(self.parameters.len())
            .and_then(|cols| cols.checked_mul(self.samples))
            .context("sample table is too large")?;
        ensure!(
            cells <= (isize::MAX as usize) / size_of::<f64>(),
            "sample table is too large"
        );
        for &q in &self.quantiles {
            fraction("quantile probability", q)?;
        }
        let mut names = HashSet::new();
        for p in &self.parameters {
            ensure!(
                !p.name.trim().is_empty() && names.insert(&p.name),
                "empty or duplicate parameter name '{}'",
                p.name
            );
        }
        names.clear();
        for out in &self.outputs {
            ensure!(
                !out.name.trim().is_empty() && names.insert(&out.name),
                "empty or duplicate output name '{}'",
                out.name
            );
            ensure!(!out.path.is_empty(), "empty path for output '{}'", out.name);
            ensure!(
                out.lower.is_none_or(f64::is_finite)
                    && out.upper.is_none_or(f64::is_finite)
                    && out.lower.zip(out.upper).is_none_or(|(a, b)| a <= b),
                "invalid limits for output '{}'",
                out.name
            );
        }
        Ok(())
    }

    fn targets(&self, template: &Value) -> Result<Vec<Target>> {
        let mut seen = HashSet::new();
        let mut targets = Vec::new();
        for (parameter, p) in self.parameters.iter().enumerate() {
            for path in std::iter::once(&p.path).chain(&p.also) {
                let (path, number) = path::resolve(template, path)
                    .with_context(|| format!("parameter '{}'", p.name))?;
                ensure!(
                    seen.insert(path.clone()),
                    "duplicate target for parameter '{}'",
                    p.name
                );
                let integer = !number.is_f64();
                let original = number.as_f64().context("invalid nominal number")?;
                if integer {
                    ensure!(
                        matches!(p.distribution, Distribution::Discrete { .. }),
                        "integer target for '{}' needs a discrete distribution",
                        p.name
                    );
                    ensure!(
                        original.abs() < (1_u64 << 53) as f64,
                        "integer target for '{}' exceeds exact range",
                        p.name
                    );
                }
                targets.push(Target {
                    path,
                    parameter,
                    mode: p.mode,
                    integer,
                    original,
                });
            }
        }
        Ok(targets)
    }

    pub(super) fn named_outputs(&self, row: &[f64]) -> Values {
        self.outputs
            .iter()
            .zip(row)
            .map(|(out, &x)| (out.name.clone(), x))
            .collect()
    }

    fn compute(&self, template: Value, targets: Vec<Target>, base: &Path) -> Result<Report> {
        let draws = self.draw()?;
        let worker = || self.model.worker(base, &targets, &self.outputs);
        let mut first = worker();
        let width = self.outputs.len();
        let nominal = match first(&template) {
            Ok(results) => {
                let mut row = vec![0.; width];
                results.project(&self.outputs, &mut row)?;
                Outcome::Solved {
                    outputs: self.named_outputs(&row),
                }
            }
            Err(e) => Outcome::Failed {
                error: format!("{e:#}"),
            },
        };
        let mut values = Vec::new();
        values.try_reserve_exact(self.samples * width)?;
        values.resize(self.samples * width, 0.);
        let evaluate =
            |input: &mut Value, run: &mut Worker, index: usize, row: &mut [f64]| -> Result<()> {
                for t in &targets {
                    let number = t.number(draws[t.parameter][index]).with_context(|| {
                        format!("parameter '{}'", self.parameters[t.parameter].name)
                    })?;
                    path::set(input, &t.path, number);
                }
                run(input)?.project(&self.outputs, row)
            };
        // Record every outcome, but keep only a bounded number of
        // diagnostics per ordered chunk unless the caller requested rows.
        let mut valid = vec![false; self.samples];
        let batch = |mut input: Value,
                     mut run: Worker,
                     start: usize,
                     rows: &mut [f64],
                     flags: &mut [bool]| {
            let mut errors = Vec::new();
            for (offset, (row, ok)) in rows.chunks_exact_mut(width).zip(flags).enumerate() {
                let i = start + offset;
                match evaluate(&mut input, &mut run, i, row) {
                    Ok(()) => *ok = true,
                    Err(e) if self.include_samples || errors.len() < super::FAILURE_EXAMPLES => {
                        errors.push((i, format!("{e:#}")));
                    }
                    Err(_) => (),
                }
            }
            errors
        };
        // Ray tracing uses the pool for each scene. Keep a single scene in
        // memory and reuse its optical samples across thermal changes.
        let failures = if matches!(
            self.model,
            Model::Coupled(_) | Model::Trace(_) | Model::Exchange(_)
        ) {
            batch(template, first, 0, &mut values, &mut valid)
        } else {
            drop(first);
            let chunk = self.samples.div_ceil(8 * rayon::current_num_threads());
            values
                .par_chunks_mut(width * chunk)
                .zip(valid.par_chunks_mut(chunk))
                .enumerate()
                .flat_map_iter(|(b, (rows, flags))| {
                    batch(template.clone(), worker(), b * chunk, rows, flags)
                })
                .collect()
        };
        self.summarize(nominal, &draws, &values, &valid, &failures)
    }
}

// Construct the model adapter once per task. The parallel loop and the
// statistics code do not depend on the solver or its result type.
type Worker<'a> = Box<dyn FnMut(&Value) -> Result<Readings> + 'a>;

impl Model {
    fn worker<'a>(&'a self, base: &'a Path, targets: &[Target], outputs: &[Output]) -> Worker<'a> {
        match self {
            Self::Solve(n) => {
                let mut worker = SteadyCases::new(n, targets.iter().map(|t| t.path.as_slice()));
                Box::new(move |v| worker.solve(v).map(Readings::Steady))
            }
            Self::Transient(_) => {
                // Repeated fields at the same time share a single report.
                // A sampled duration may exclude the last requested indices.
                let indices: BTreeSet<_> = outputs
                    .iter()
                    .filter_map(|out| match out.path.first() {
                        Some(Selector::Index(i)) => Some(*i),
                        _ => None,
                    })
                    .collect();
                Box::new(move |v| {
                    let input = query::Transient::deserialize(v)?;
                    let results = input.run_where(|i| indices.contains(&i))?;
                    Ok(Readings::History(
                        indices.iter().copied().zip(results).collect(),
                    ))
                })
            }
            Self::Material(_) => {
                Box::new(|v| Readings::other(&query::MaterialQuery::deserialize(v)?.sample()?))
            }
            Self::Reduce(_) => {
                Box::new(|v| Readings::other(&mesh::Mesh::deserialize(v)?.reduce()?))
            }
            Self::Field(_) => {
                Box::new(|v| Readings::other(&query::FieldQuery::deserialize(v)?.run()?))
            }
            Self::Contacts(_) => Box::new(|v| {
                Readings::other(contact::Study::deserialize(v)?.run()?.require_converged()?)
            }),
            Self::Coupled(s) => coupled_worker(s, base, targets).unwrap_or_else(|| {
                Box::new(move |v| {
                    Readings::other(
                        coupled::Study::deserialize(v)?
                            .run_in(base)?
                            .require_converged()?,
                    )
                })
            }),
            Self::Trace(_) => {
                Box::new(move |v| Readings::other(&rays::Trace::deserialize(v)?.run_in(base)?))
            }
            Self::Exchange(_) => {
                Box::new(move |v| Readings::other(&rays::Exchange::deserialize(v)?.run_in(base)?))
            }
        }
    }
}

fn coupled_worker(s: &coupled::Study, base: &Path, targets: &[Target]) -> Option<Worker<'static>> {
    use Selector::{Index, Key};
    for target in targets {
        match target.path.as_slice() {
            [Key(group), ..] if group == "network" || group == "contacts" => {}
            [Key(group), Index(_), Key(field), ..] if group == "meshes" && field == "material" => {}
            _ => return None,
        }
    }
    let mut prepared = s.prepare_in(base).ok()?;
    Some(Box::new(move |v| {
        let network = Network::deserialize(&v["network"])?;
        let contacts = Vec::deserialize(&v["contacts"])?;
        let materials = v["meshes"]
            .as_array()
            .context("missing meshes")?
            .iter()
            .map(|m| crate::Material::deserialize(&m["material"]))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        Readings::other(
            prepared
                .run_sample(network, contacts, materials)?
                .require_converged()?,
        )
    }))
}
