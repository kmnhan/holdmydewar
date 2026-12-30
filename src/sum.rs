/// Return the rounded sum and the part lost to rounding (TwoSum).
#[inline]
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_rounded = sum - a;
    (sum, (a - (sum - b_rounded)) + (b - b_rounded))
}

/// Neumaier summation retains small terms when larger terms cancel.
#[derive(Clone, Copy, Default)]
pub(crate) struct CompensatedSum {
    sum: f64,
    correction: f64,
}

impl CompensatedSum {
    pub(crate) fn new(sum: f64) -> Self {
        Self {
            sum,
            correction: 0.,
        }
    }
    #[inline]
    pub(crate) fn add(&mut self, value: f64) {
        let total = self.sum + value;
        self.correction += if self.sum.abs() >= value.abs() {
            (self.sum - total) + value
        } else {
            (value - total) + self.sum
        };
        self.sum = total;
    }

    pub(crate) fn total(self) -> f64 {
        self.sum + self.correction
    }

    pub(crate) fn parts(self) -> (f64, f64) {
        two_sum(self.sum, self.correction)
    }
}
