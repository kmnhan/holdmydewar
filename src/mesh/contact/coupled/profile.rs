//! Opt-in wall clocks outside all ray and element loops. The pooled solve
//! and independent validation are timed separately to avoid double counting.
use super::View;
use serde::Serialize;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::time::Instant;

#[derive(Default)]
pub(in super::super) struct Clock(AtomicU64);
pub(in super::super) struct Interval<'a> {
    elapsed: &'a AtomicU64,
    start: Instant,
}
impl Clock {
    pub(in super::super) fn start(&self) -> Interval<'_> {
        Interval {
            elapsed: &self.0,
            start: Instant::now(),
        }
    }
    fn seconds(&self) -> f64 {
        self.0.load(Relaxed) as f64 * 1e-9
    }
}
impl Drop for Interval<'_> {
    fn drop(&mut self) {
        self.elapsed
            .fetch_add(self.start.elapsed().as_nanos() as u64, Relaxed);
    }
}

#[derive(Default)]
pub(in super::super) struct Timers {
    pub assembly: Clock,
    pub linear: Clock,
    pub network: Clock,
    pub transfer: Clock,
    pub validation: Clock,
    pub max_ports: AtomicUsize,
    pub max_edges: AtomicUsize,
    pub reductions: AtomicUsize,
    pub direct_solves: AtomicUsize,
}
impl<'a> View<'a> {
    pub(in super::super) fn timers(self) -> Option<&'a Timers> {
        self.data.timers.as_ref().filter(|_| self.omit.is_none())
    }
}

#[derive(Debug, Serialize)]
pub struct Profile {
    pub elapsed_s: f64,
    pub transport_s: f64,
    pub remap_s: f64,
    pub assembly_s: f64,
    pub linear_s: f64,
    pub network_s: f64,
    pub validation_s: f64,
    pub max_terminals: usize,
    pub max_radiation_edges: usize,
    pub reductions: usize,
    pub direct_solves: usize,
}
impl Timers {
    pub(super) fn report(&self, started: Instant, transport: &Clock) -> Profile {
        Profile {
            elapsed_s: started.elapsed().as_secs_f64(),
            transport_s: transport.seconds(),
            remap_s: self.transfer.seconds(),
            assembly_s: self.assembly.seconds(),
            linear_s: self.linear.seconds(),
            network_s: self.network.seconds(),
            validation_s: self.validation.seconds(),
            max_terminals: self.max_ports.load(Relaxed),
            max_radiation_edges: self.max_edges.load(Relaxed),
            reductions: self.reductions.load(Relaxed),
            direct_solves: self.direct_solves.load(Relaxed),
        }
    }
}
