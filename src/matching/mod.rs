pub(crate) mod assignment;
// Only consumer is tests::bnb_automorphisms_matches_naive; the CShM search itself
// prunes by bounds, not by automorphisms.
#[cfg(test)]
pub(crate) mod automorphism;
pub(crate) mod belts;
pub(crate) mod bounds;
pub(crate) mod linalg;
pub(crate) mod permutations;
#[cfg(test)]
mod tests;
