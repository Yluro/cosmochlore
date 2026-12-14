//! `cosmochlore license`: the terms and conditions of LICENSE.md, or with `w` only the warranty.

use crate::cli::{LicenseArgs, LicensePart};
use std::io::Result;

const LICENSE: &str = include_str!("../../LICENSE.md");
const TERMS: &str = "  0. Definitions.";
const WARRANTY: &str = "  15. Disclaimer of Warranty.";
const END_OF_TERMS: &str = "END OF TERMS AND CONDITIONS";

/// `w`: sections 15-17 (warranty, liability); none: sections 0-17, the terms and conditions.
fn text(part: Option<LicensePart>) -> &'static str {
    let end = LICENSE.find(END_OF_TERMS).unwrap_or(LICENSE.len());
    let heading = if let Some(LicensePart::W) = part {
        WARRANTY
    } else {
        TERMS
    };
    let start = LICENSE[..end].find(heading).unwrap_or(0);
    LICENSE[start..end].trim_end()
}

/// `cosmochlore license [w]`.
pub fn license(args: &LicenseArgs, silent: bool) -> Result<()> {
    say!(silent, "{}", text(args.part));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conditions_span_sections_0_to_17() {
        let c = text(None);
        assert!(c.starts_with(TERMS));
        assert!(c.contains("  17. Interpretation of Sections 15 and 16."));
        assert!(!c.contains(END_OF_TERMS));
    }
}
