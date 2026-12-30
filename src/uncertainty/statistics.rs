use super::{
    Case, Correlation, Extremum, Limits, Method, Outcome, Output, Quantile, Report, Study, Summary,
    Values,
};
use anyhow::{ensure, Result};
use rayon::prelude::*;
use std::collections::BTreeMap;

// Keep the reduction tree independent of the number of workers.
fn sum(xs: &[f64]) -> f64 {
    if xs.len() <= 32 {
        xs.iter().sum()
    } else {
        let (a, b) = xs.split_at(xs.len() / 2);
        sum(a) + sum(b)
    }
}

struct Moments {
    mean: f64,
    std_dev: Option<f64>,
    // Centered values with unit Euclidean norm. Empty for a constant input.
    unit: Vec<f64>,
}

impl Moments {
    fn new(mut values: Vec<f64>) -> Result<Self> {
        let n = values.len();
        // A large common offset must not hide a small temperature spread.
        let origin = values[0];
        for x in &mut values {
            *x -= origin;
        }
        let shift = sum(&values) / n as f64;
        let mean = origin + shift;
        ensure!(mean.is_finite(), "mean outside numeric range");
        let mut scale = 0.0_f64;
        for x in &mut values {
            *x -= shift;
            scale = scale.max(x.abs());
        }
        if scale == 0. {
            return Ok(Self {
                mean,
                std_dev: (n > 1).then_some(0.),
                unit: vec![],
            });
        }
        let mut squares = 0.;
        for x in &mut values {
            *x /= scale;
            squares += *x * *x;
        }
        let std_dev = scale * (squares / (n - 1) as f64).sqrt();
        ensure!(
            std_dev.is_finite(),
            "standard deviation outside numeric range"
        );
        let norm = squares.sqrt();
        for x in &mut values {
            *x /= norm;
        }
        Ok(Self {
            mean,
            std_dev: Some(std_dev),
            unit: values,
        })
    }

    fn correlation(&self, other: &Self) -> Option<f64> {
        if self.unit.is_empty() || other.unit.is_empty() {
            return None;
        }
        let r: f64 = self.unit.iter().zip(&other.unit).map(|(x, y)| x * y).sum();
        Some(r.clamp(-1., 1.))
    }
}

fn order(xs: &[f64]) -> Vec<usize> {
    let mut indices: Vec<_> = (0..xs.len()).collect();
    indices.sort_unstable_by(|&i, &j| xs[i].total_cmp(&xs[j]).then(i.cmp(&j)));
    indices
}

// Assign the average rank to each tie, including discrete measurements.
fn ranks(xs: &[f64], order: &[usize]) -> Result<Moments> {
    let mut ranks = vec![0.; order.len()];
    let mut first = 0;
    while first < order.len() {
        let mut end = first + 1;
        while end < order.len() && xs[order[end]] == xs[order[first]] {
            end += 1;
        }
        let rank = (first + end - 1) as f64 / 2.;
        for &index in &order[first..end] {
            ranks[index] = rank;
        }
        first = end;
    }
    Moments::new(ranks)
}

fn quantile(xs: &[f64], order: &[usize], probability: f64) -> Quantile {
    let position = probability * (order.len() - 1) as f64;
    let left = xs[order[position.floor() as usize]];
    let right = xs[order[position.ceil() as usize]];
    let value = left + position.fract() * (right - left);
    Quantile { probability, value }
}

impl Output {
    fn has_limits(&self) -> bool {
        self.lower.is_some() || self.upper.is_some()
    }

    fn within(&self, value: f64) -> bool {
        self.lower.is_none_or(|x| x <= value) && self.upper.is_none_or(|x| value <= x)
    }
}

impl Study {
    fn limits(&self, checks: impl ExactSizeIterator<Item = bool>) -> Result<Limits> {
        let total = self.samples;
        let solved = checks.len();
        let group_size = total / self.replicates;
        let mut groups =
            if solved == total && self.method == Method::LatinHypercube && self.replicates > 1 {
                vec![0.; self.replicates]
            } else {
                vec![]
            };
        let mut within = 0;
        for (i, pass) in checks.enumerate() {
            if pass {
                within += 1;
                if !groups.is_empty() {
                    groups[i / group_size] += 1.;
                }
            }
        }
        let fraction_within = match solved {
            0 => None,
            n => Some(within as f64 / n as f64),
        };
        let fraction_se = if !groups.is_empty() {
            for count in &mut groups {
                *count /= group_size as f64;
            }
            Moments::new(groups)?
                .std_dev
                .map(|s| s / (self.replicates as f64).sqrt())
        } else if self.method == Method::MonteCarlo && solved == total && solved > 1 {
            let p = within as f64 / total as f64;
            Some((p * (1. - p) / (total - 1) as f64).sqrt())
        } else {
            None
        };
        Ok(Limits {
            within,
            fraction_within,
            fraction_se,
            fraction_range: [
                within as f64 / total as f64,
                (total - solved + within) as f64 / total as f64,
            ],
        })
    }

    fn mean_se(&self, xs: &[f64], moments: &Moments) -> Result<Option<f64>> {
        if xs.len() != self.samples {
            return Ok(None);
        }
        if self.method == Method::MonteCarlo {
            return Ok(moments.std_dev.map(|s| s / (self.samples as f64).sqrt()));
        }
        if self.replicates == 1 {
            return Ok(None);
        }
        // Rows within a Latin hypercube are dependent. Estimate sampling
        // variation from independent designs, never from the pooled spread.
        let means = xs
            .chunks_exact(self.samples / self.replicates)
            .map(|chunk| Moments::new(chunk.to_vec()).map(|m| m.mean))
            .collect::<Result<_>>()?;
        Ok(Moments::new(means)?
            .std_dev
            .map(|s| s / (self.replicates as f64).sqrt()))
    }

    pub(super) fn summarize(
        &self,
        nominal: Outcome,
        draws: &[Vec<f64>],
        rows: &[f64],
        valid: &[bool],
        failures: &[(usize, String)],
    ) -> Result<Report> {
        let width = self.outputs.len();
        let row = |i: usize| &rows[i * width..(i + 1) * width];
        let inputs = |i: usize| -> Values {
            self.parameters
                .iter()
                .zip(draws)
                .map(|(p, arr)| (p.name.clone(), arr[i]))
                .collect()
        };
        let successful: Vec<_> = valid
            .iter()
            .enumerate()
            .filter_map(|(i, &ok)| ok.then_some(i))
            .collect();
        let solved = successful.len();
        let joint_limits = self
            .outputs
            .iter()
            .any(Output::has_limits)
            .then(|| {
                self.limits(successful.iter().map(|&i| {
                    self.outputs
                        .iter()
                        .zip(row(i))
                        .all(|(out, &x)| out.within(x))
                }))
            })
            .transpose()?;

        let mut outputs = BTreeMap::new();
        if solved > 0 {
            let columns = draws
                .par_iter()
                .map(|draws| {
                    let xs: Vec<_> = successful.iter().map(|&i| draws[i]).collect();
                    let ranked = ranks(&xs, &order(&xs))?;
                    Ok((Moments::new(xs)?, ranked))
                })
                .collect::<Result<Vec<_>>>()?;
            outputs = self
                .outputs
                .par_iter()
                .enumerate()
                .map(|(col, output)| {
                    let xs: Vec<_> = successful.iter().map(|&i| row(i)[col]).collect();
                    let ordered = order(&xs);
                    let ranked = ranks(&xs, &ordered)?;
                    let moments = Moments::new(xs.clone())?;
                    let correlations = self
                        .parameters
                        .iter()
                        .zip(&columns)
                        .map(|(p, (raw, rank))| {
                            (
                                p.name.clone(),
                                Correlation {
                                    pearson: moments.correlation(raw),
                                    spearman: ranked.correlation(rank),
                                },
                            )
                        })
                        .collect();
                    let quantiles = self
                        .quantiles
                        .iter()
                        .map(|&p| quantile(&xs, &ordered, p))
                        .collect();
                    let extreme = |k: usize| {
                        let index = successful[ordered[k]];
                        Extremum {
                            value: xs[ordered[k]],
                            index,
                            inputs: inputs(index),
                        }
                    };
                    let limits = output
                        .has_limits()
                        .then(|| self.limits(xs.iter().map(|&x| output.within(x))))
                        .transpose()?;
                    Ok((
                        output.name.clone(),
                        Summary {
                            mean: moments.mean,
                            std_dev: moments.std_dev,
                            mean_se: self.mean_se(&xs, &moments)?,
                            min: extreme(0),
                            max: extreme(solved - 1),
                            quantiles,
                            limits,
                            correlations,
                        },
                    ))
                })
                .collect::<Result<_>>()?;
        }

        let failure = |(i, message): &(usize, String)| Case {
            index: *i,
            inputs: inputs(*i),
            outcome: Outcome::Failed {
                error: message.clone(),
            },
        };
        let cases = self.include_samples.then(|| {
            let mut errors = failures.iter().peekable();
            (0..self.samples)
                .map(|i| {
                    if let Some(error) = errors.next_if(|(j, _)| *j == i) {
                        failure(error)
                    } else {
                        Case {
                            index: i,
                            inputs: inputs(i),
                            outcome: Outcome::Solved {
                                outputs: self.named_outputs(row(i)),
                            },
                        }
                    }
                })
                .collect()
        });
        Ok(Report {
            method: self.method,
            seed: self.seed,
            samples: self.samples,
            replicates: self.replicates,
            nominal,
            solved,
            failed: self.samples - solved,
            outputs,
            joint_limits,
            failures: failures
                .iter()
                .take(super::FAILURE_EXAMPLES)
                .map(failure)
                .collect(),
            cases,
        })
    }
}
