//! One observation includes every contribution of a primary history.
//! Guided rays and their complementary rays share the same launch point.
//! They are correlated and must never count as independent samples.
use super::{cosine, tangent, Finish, Frame, Launch, Ray, Rng, Sampling, Tally, Targets, World, V};

#[derive(Clone, Copy)]
struct Vertex {
    frame: Frame,
    // The actual estimator weight is divided when directions split.
    weight: f64,
    // Only material reflectances count toward the physical cutoff.
    survival: f64,
    bounces: usize,
}

impl Vertex {
    fn new(mut frame: Frame, reverse: bool) -> Self {
        if reverse {
            frame.normal = -frame.normal;
            frame.y = -frame.y;
        }
        Self {
            frame,
            weight: 1.,
            survival: 1.,
            bounces: 0,
        }
    }
}

/// One saved diffuse continuation. Reservoir sampling carries the *sum* of
/// the residual branch weights at a representative vertex, chosen in
/// proportion to each weight. This avoids an exponentially growing ray tree.
#[derive(Default)]
struct Reservoir(Option<Vertex>);
impl Reservoir {
    #[inline]
    fn offer(&mut self, mut next: Vertex, rng: &mut Rng) {
        if let Some(old) = &mut self.0 {
            let total = old.weight + next.weight;
            if rng.f64() * total < next.weight {
                next.weight = total;
                *old = next;
            } else {
                old.weight = total;
            }
        } else {
            self.0 = Some(next);
        }
    }
}

pub(super) trait Recorder {
    type Point: super::geometry::Site;
    const LOCAL: bool;
    fn record(
        &mut self,
        history: usize,
        origin: Self::Point,
        source: usize,
        back: bool,
        hit: Self::Point,
        weight: f64,
    );
}

impl Recorder for () {
    type Point = ();
    const LOCAL: bool = false;
    #[inline(always)]
    fn record(&mut self, _: usize, _: (), _: usize, _: bool, _: (), _: f64) {}
}

struct Walker<'a, const SPARSE: bool, const INDEXED: bool, R: Recorder> {
    recorder: &'a mut R,
    origin: R::Point,
    sample: usize,
    world: &'a World,
    options: &'a Sampling,
    rng: Rng,
    targets: Targets,
    tally: Tally,
    power: &'a [f64],
    reflected: f64,
    weights: Vec<f64>,
    touched: Vec<usize>,
    // At most two starting points and two directions per point. Coalesce
    // first hits by source before computing any per-history statistics.
    first: [(usize, f64); 4],
    n_first: usize,
}

impl<const SPARSE: bool, const INDEXED: bool, R: Recorder> Walker<'_, SPARSE, INDEXED, R> {
    #[inline(always)]
    fn hit(&self, ray: &Ray) -> (f64, V, Finish, R::Point) {
        let mut site = R::Point::default();
        let mut nearest = f64::INFINITY;
        let mut n = V::zeros();
        let mut hit = Finish {
            source: 0,
            epsilon: 1.,
            specular: 0.,
        };
        let objects = &self.world.objects;
        if INDEXED {
            if let Some((i, t, normal, point)) = self.world.index.nearest(ray, objects) {
                site = point;
                nearest = t;
                n = normal;
                hit = objects[i].1[usize::from(n.dot(&ray.dir) > 0.)];
            }
        } else {
            for (shape, finish) in objects {
                if let Some((t, normal, point)) = shape.hit(ray, nearest) {
                    site = point;
                    nearest = t;
                    n = normal;
                    hit = finish[usize::from(n.dot(&ray.dir) > 0.)];
                }
            }
        }
        (nearest, n, hit, site)
    }

    #[inline]
    fn record_first(&mut self, i: usize, weight: f64, absorbed: f64) {
        self.tally.direct[i] += absorbed;
        for (prev, w) in &mut self.first[..self.n_first] {
            if *prev == i {
                *w += weight;
                return;
            }
        }
        self.first[self.n_first] = (i, weight);
        self.n_first += 1;
    }

    /// Trace the actual geometry starting at the vertex, including any
    /// intervening obstruction. Stop at the next diffuse event if splitting
    /// is enabled. Mirror directions are never randomized by a window.
    #[inline]
    fn walk<const SPLIT: bool>(&mut self, mut v: Vertex, d: V) -> Option<Vertex> {
        let mut ray = Ray {
            origin: v.frame.center,
            dir: d,
            min: self.options.epsilon_m,
        };
        loop {
            let (distance, mut n, hit, site) = self.hit(&ray);
            self.tally.hits += u64::from(distance.is_finite());
            let deposited = v.weight * hit.epsilon;
            if R::LOCAL {
                self.recorder.record(
                    self.sample,
                    self.origin,
                    hit.source,
                    n.dot(&ray.dir) > 0.,
                    site,
                    deposited,
                );
            } else {
                if v.bounces == 0 {
                    self.record_first(hit.source, v.weight, deposited);
                } else {
                    self.reflected += deposited * self.power[hit.source];
                }
                if SPARSE && deposited > 0. && self.weights[hit.source] == 0. {
                    self.touched.push(hit.source);
                }
                self.weights[hit.source] += deposited;
            }
            v.weight -= deposited;
            v.survival -= v.survival * hit.epsilon;
            v.bounces += 1;
            if v.weight <= 0.
                || v.survival <= self.options.min_weight
                || v.bounces >= self.options.max_bounces
            {
                self.tally.remaining += v.weight;
                return None;
            }
            ray.origin += distance * ray.dir;
            if n.dot(&ray.dir) > 0. {
                n = -n;
            }
            if hit.specular > 0. && self.rng.f64() < hit.specular {
                ray.dir = (ray.dir - 2. * n.dot(&ray.dir) * n).normalize();
            } else {
                let x = tangent(n);
                let y = n.cross(&x);
                if SPLIT {
                    v.frame = Frame {
                        center: ray.origin,
                        normal: n,
                        x,
                        y,
                    };
                    return Some(v);
                }
                ray.dir = cosine(n, x, y, &mut self.rng);
            }
        }
    }

    fn history(&mut self, mut v: Vertex) {
        if self.world.guides.len() > 0 {
            for _ in 0..self.world.guided_legs {
                let mut pending = Reservoir::default();
                loop {
                    let f = v.frame;
                    self.targets
                        .prepare(&self.world.guides, &f, self.options.epsilon_m);
                    if let Some((d, w)) = self.targets.sample(f.normal, &mut self.rng) {
                        let mut aimed = v;
                        aimed.weight *= w;
                        v.weight -= aimed.weight;
                        self.tally.guided += 1;
                        if let Some(next) = self.walk::<true>(aimed, d) {
                            pending.offer(next, &mut self.rng);
                        }
                    }
                    // Draw independently from the cosine law conditional on
                    // missing the union. Its expected weight is 1 - P(union).
                    let d = loop {
                        let d = cosine(f.normal, f.x, f.y, &mut self.rng);
                        if !self.targets.contains(d) {
                            break d;
                        }
                    };
                    let Some(next) = self.walk::<true>(v, d) else {
                        break;
                    };
                    v = next;
                }
                let Some(next) = pending.0 else {
                    return;
                };
                v = next;
            }
        }
        // No windows, or the guided-leg budget has been used. Always finish
        // the remaining physical path under the ordinary cosine law.
        let f = v.frame;
        let d = cosine(f.normal, f.x, f.y, &mut self.rng);
        self.walk::<false>(v, d);
    }
}

impl Sampling {
    pub(super) fn histories<const SPARSE: bool, const INDEXED: bool>(
        &self,
        w: &Launch<'_>,
        reverse: bool,
        count: usize,
        seed: u64,
    ) -> Tally {
        self.recorded::<SPARSE, INDEXED, _>(w, reverse, count, seed, &mut ())
    }

    pub(super) fn recorded<const SPARSE: bool, const INDEXED: bool, R: Recorder>(
        &self,
        w: &Launch<'_>,
        reverse: bool,
        count: usize,
        seed: u64,
        recorder: &mut R,
    ) -> Tally {
        let m = if R::LOCAL { 0 } else { w.world.names.len() };
        let mut walker = Walker::<SPARSE, INDEXED, R> {
            recorder,
            sample: 0,
            origin: R::Point::default(),
            world: w.world,
            options: self,
            rng: Rng::with_seed(seed),
            targets: Targets::default(),
            tally: Tally::new(m),
            power: &w.power,
            reflected: 0.,
            weights: vec![0.; m],
            touched: Vec::new(),
            first: [(0, 0.); 4],
            n_first: 0,
        };
        let net_per_weight = &w.net_per_weight[usize::from(reverse)];
        for sample in 1..=count {
            walker.sample = sample;
            let ((f, ordinary_point), targeted) = w.positions[usize::from(reverse)].draw(
                &w.world.objects[w.index].0,
                &w.probe_cdf,
                &mut walker.rng,
            );
            let mut ordinary = Vertex::new(f, reverse);
            if let Some(((aimed, point), weight)) = targeted {
                walker.origin = point;
                walker.tally.origins += 1;
                ordinary.weight -= weight;
                walker.history(Vertex {
                    weight,
                    ..Vertex::new(aimed, reverse)
                });
            }
            walker.origin = ordinary_point;
            walker.history(ordinary);
            if R::LOCAL {
                continue;
            }
            for &(i, v) in &walker.first[..walker.n_first] {
                walker.tally.first[i].add(v);
            }
            walker.n_first = 0;
            let mut incoming = 0.;
            let mut net = 0.;
            let mut observe = |i: usize, v: f64| {
                walker.tally.weights[i].add(v);
                incoming += v * w.power[i];
                net += v * net_per_weight[i];
            };
            if SPARSE {
                walker.touched.sort_unstable();
                for i in walker.touched.drain(..) {
                    observe(i, std::mem::take(&mut walker.weights[i]));
                }
            } else {
                for (i, v) in walker.weights.iter_mut().enumerate() {
                    observe(i, std::mem::take(v));
                }
            }
            walker
                .tally
                .reflected
                .observe(std::mem::take(&mut walker.reflected), sample as f64);
            walker.tally.incident.observe(incoming, sample as f64);
            walker.tally.net.observe(net, sample as f64);
        }
        walker.tally.n = count;
        walker.tally
    }
}
