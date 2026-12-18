//! General math helpers.

/// Greatest common divisor, with `gcd(0, n) == n`.
pub(crate) fn gcd(a: usize, b: usize) -> usize {
    if b == 0 { a } else { gcd(b, a % b) }
}
