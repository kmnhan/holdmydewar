use super::{Parameter, Study};
use crate::{nonnegative, positive};
use anyhow::{ensure, Context, Result};
use fastrand::Rng;
use nalgebra::DMatrix;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use statrs::distribution::{ContinuousCDF, Normal};

/// Sampling method for each independent replicate.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    /// One randomly located draw per equal-probability interval, in random order.
    #[default]
    LatinHypercube,
    /// Independent draws with replacement.
    MonteCarlo,
}

/// Dependence between the normal scores of selected parameters. The
/// correlation matrix follows the specified parameter order.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GaussianCopula {
    pub parameters: Vec<String>,
    pub correlation: Vec<Vec<f64>>,
}

impl GaussianCopula {
    fn factor(&self, parameters: &[Parameter]) -> Result<(Vec<usize>, DMatrix<f64>)> {
        let n = self.parameters.len();
        let a = &self.correlation;
        ensure!(
            n >= 2 && a.len() == n && a.iter().all(|row| row.len() == n),
            "gaussian_copula needs two or more parameters and a matching square matrix"
        );
        let mut indices = Vec::with_capacity(n);
        for (i, name) in self.parameters.iter().enumerate() {
            let col = parameters
                .iter()
                .position(|p| &p.name == name)
                .with_context(|| format!("unknown parameter '{name}' in gaussian_copula"))?;
            ensure!(
                !indices.contains(&col),
                "duplicate parameter '{name}' in gaussian_copula"
            );
            indices.push(col);
            ensure!(a[i][i] == 1., "the correlation diagonal must be one");
            for j in 0..i {
                ensure!(
                    a[i][j] == a[j][i] && a[i][j].abs() < 1.,
                    "correlations must be symmetric and strictly between -1 and 1"
                );
            }
        }
        let factor = DMatrix::from_fn(n, n, |i, j| a[i][j])
            .cholesky()
            .context("correlation matrix must be positive definite")?
            .l();
        Ok((indices, factor))
    }
}

fn correlate(draws: &mut [Vec<f64>], indices: &[usize], l: &DMatrix<f64>) {
    let mut columns: Vec<_> = indices
        .iter()
        .map(|&i| std::mem::take(&mut draws[i]))
        .collect();
    columns.par_iter_mut().for_each(|xs| {
        for x in xs {
            *x = Normal::standard().inverse_cdf(*x);
        }
    });
    // Apply the lower triangle in reverse row order, so each input column
    // remains available until its last use. No second sample table is needed.
    for i in (1..columns.len()).rev() {
        let (src, dst) = columns.split_at_mut(i);
        let column = &mut dst[0];
        for x in column.iter_mut() {
            *x *= l[(i, i)];
        }
        for (j, xs) in src.iter().enumerate() {
            let coefficient = l[(i, j)];
            if coefficient != 0. {
                for (x, &y) in column.iter_mut().zip(xs) {
                    *x = coefficient.mul_add(y, *x);
                }
            }
        }
    }
    for (&i, column) in indices.iter().zip(columns) {
        draws[i] = column;
    }
}

/// Distribution of one input before application to its targets.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Distribution {
    Uniform {
        min: f64,
        max: f64,
    },
    LogUniform {
        min: f64,
        max: f64,
    },
    Triangular {
        min: f64,
        mode: f64,
        max: f64,
    },
    Normal {
        mean: f64,
        std_dev: f64,
    },
    /// The standard deviation applies to the natural logarithm of the input.
    Lognormal {
        median: f64,
        log_std_dev: f64,
    },
    /// The default gives each entry equal probability.
    Discrete {
        values: Vec<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        weights: Option<Vec<f64>>,
    },
}

impl Distribution {
    // Generate a column at a time. Hoist validation, logarithms and the
    // discrete cumulative weights out of the inner loop.
    fn transform(&self, p: &mut [f64], normal_scores: bool) -> Result<()> {
        let gaussian = matches!(self, Self::Normal { .. } | Self::Lognormal { .. });
        if normal_scores && !gaussian {
            for x in p.iter_mut() {
                *x = Normal::standard().cdf(*x).min(1. - 0.5 * f64::EPSILON);
            }
        } else if !normal_scores && gaussian {
            for x in p.iter_mut() {
                *x = Normal::standard().inverse_cdf(*x);
            }
        }
        let bounds = |lo: f64, hi: f64| {
            ensure!(
                lo < hi && (hi - lo).is_finite(),
                "require finite min < max and finite range"
            );
            Ok(())
        };
        match *self {
            Self::Uniform { min, max } => {
                bounds(min, max)?;
                for u in p.iter_mut() {
                    *u = (max - min).mul_add(*u, min);
                }
            }
            Self::LogUniform { min, max } => {
                positive("min", min)?;
                bounds(min, max)?;
                let (start, width) = (min.ln(), max.ln() - min.ln());
                for u in p.iter_mut() {
                    *u = width.mul_add(*u, start).exp();
                }
            }
            Self::Triangular { min, mode, max } => {
                bounds(min, max)?;
                ensure!((min..=max).contains(&mode), "require min <= mode <= max");
                let width = max - min;
                let cut = (mode - min) / width;
                for u in p.iter_mut() {
                    *u = if *u < cut {
                        min + width * (*u * cut).sqrt()
                    } else {
                        max - width * ((1. - *u) * (1. - cut)).sqrt()
                    };
                }
            }
            Self::Normal { mean, std_dev } => {
                ensure!(mean.is_finite(), "mean must be finite");
                positive("std_dev", std_dev)?;
                for u in p.iter_mut() {
                    *u = std_dev.mul_add(*u, mean);
                }
            }
            Self::Lognormal {
                median,
                log_std_dev,
            } => {
                positive("median", median)?;
                positive("log_std_dev", log_std_dev)?;
                let loc = median.ln();
                for u in p.iter_mut() {
                    *u = log_std_dev.mul_add(*u, loc).exp();
                    ensure!(*u > 0., "lognormal draw underflowed");
                }
            }
            Self::Discrete {
                ref values,
                ref weights,
            } => {
                ensure!(
                    !values.is_empty() && values.iter().all(|x| x.is_finite()),
                    "supply finite discrete values"
                );
                let mut indices: Vec<_> = (0..values.len()).collect();
                indices.sort_unstable_by(|&i, &j| values[i].total_cmp(&values[j]));
                if let Some(weights) = weights {
                    ensure!(weights.len() == values.len(), "supply one weight per value");
                    let mut cumulative = Vec::with_capacity(weights.len());
                    let mut total = 0.;
                    for &index in &indices {
                        let w = weights[index];
                        nonnegative("weight", w)?;
                        total += w;
                        cumulative.push(total);
                    }
                    positive("sum of weights", total)?;
                    for x in &mut cumulative {
                        *x /= total;
                    }
                    for u in p.iter_mut() {
                        *u = values[indices[cumulative.partition_point(|&x| x <= *u)]];
                    }
                } else {
                    for u in p.iter_mut() {
                        *u = values[indices[(*u * values.len() as f64) as usize]];
                    }
                }
            }
        }
        ensure!(
            p.iter().all(|x| x.is_finite()),
            "distribution produced a nonfinite draw"
        );
        Ok(())
    }
}

// Midpoints of 2^52 bins exclude both singular endpoints of the
// normal quantile. Adjacent bins differ by 2^-52.
fn open_unit(bits: u64) -> f64 {
    ((bits >> 12) as f64 + 0.5) * f64::EPSILON
}

impl Study {
    pub(super) fn draw(&self) -> Result<Vec<Vec<f64>>> {
        let factor = self
            .gaussian_copula
            .as_ref()
            .map(|c| c.factor(&self.parameters))
            .transpose()?;
        // Assign a stream to each dimension before scheduling. No worker
        // takes a random number from another worker's stream.
        let mut root = Rng::with_seed(self.seed);
        let seeds: Vec<_> = self.parameters.iter().map(|_| root.u64(..)).collect();
        let mut columns = seeds
            .into_par_iter()
            .map(|seed| self.column(seed))
            .collect::<Result<Vec<_>>>()?;
        let mut normal_scores = vec![false; columns.len()];
        if let Some((indices, l)) = factor {
            correlate(&mut columns, &indices, &l);
            for i in indices {
                normal_scores[i] = true;
            }
        }
        self.parameters
            .par_iter()
            .zip(&mut columns)
            .zip(normal_scores)
            .try_for_each(|((p, column), scores)| {
                p.distribution
                    .transform(column, scores)
                    .with_context(|| format!("parameter '{}'", p.name))
            })?;
        Ok(columns)
    }

    fn column(&self, seed: u64) -> Result<Vec<f64>> {
        let mut rng = Rng::with_seed(seed);
        let mut draws = Vec::new();
        draws.try_reserve_exact(self.samples)?;
        let count = self.samples / self.replicates;
        for _ in 0..self.replicates {
            let start = draws.len();
            for j in 0..count {
                let u = open_unit(rng.u64(..));
                draws.push(match self.method {
                    Method::LatinHypercube => {
                        // Stratification can round the last draw up to 1.
                        ((j as f64 + u) / count as f64).min(1. - 0.5 * f64::EPSILON)
                    }
                    Method::MonteCarlo => u,
                });
            }
            if self.method == Method::LatinHypercube {
                rng.shuffle(&mut draws[start..]);
            }
        }
        Ok(draws)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_draws_cover_the_entire_open_interval() {
        let lo = open_unit(0);
        let hi = open_unit(u64::MAX);
        assert!(lo > 0. && lo < f64::EPSILON);
        assert!(hi < 1. && hi > 1. - f64::EPSILON);
        assert_eq!(1. - hi, lo);
        assert_eq!(open_unit(1 << 12) - lo, f64::EPSILON);
        let mut ps = [lo, 0.025, 0.5, 0.975, hi];
        Distribution::Normal {
            mean: 0.,
            std_dev: 1.,
        }
        .transform(&mut ps, false)
        .unwrap();
        assert!(ps[0] < -8. && ps[4] > 8.);
        assert!((ps[1] + 1.959963984540054).abs() < 1e-12);
        assert_eq!(ps[2], 0.);
        assert!((ps[3] - 1.959963984540054).abs() < 1e-12);
    }
}
