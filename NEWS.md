# DeCoTUR 1.0.0

API and output changes are breaking changes, so existing scripts must be updated to accommodate the changes.

## Performance improvements

- Collapse traits with identical directional-change patterns
  to avoid redundant association calculations.
- Use matrix multiplication to calculate association scores.
- Construct directional-change patterns in chunks to reduce
  memory requirements.
- Group identical Poisson-binomial null distributions to
  avoid redundant probability calculations.
- Expand pattern-level associations into individual trait
  pairs only after significance testing.

## Statistical improvements

- Use exact Poisson-binomial convolution for significance
  testing instead of the refined normal approximation,
  improving accuracy in extreme probability tails.
- Preserve Bonferroni correction across all distinct pairs
  of retained traits.

## Changes to output

- `get_scores()` returns only statistically significant
  trait associations.
- Returned p-values are unadjusted; multiple-testing
  correction is applied to the significance threshold.
- Analyses yielding no significant associations return
  an empty data frame with consistent column names.

## Bug fixes and robustness

- Validate presence-absence matrix entries and reject
  missing or nonbinary values.
- Detect incompatible matrix dimensions and mismatched
  genome ordering.
- Support both matrix and data frame inputs.
- Handle analyses with fewer than two retained traits.
- Prevent unintended dimension reduction during filtering.
- Correct genome ordering in the bundled example datasets.

## Documentation and testing

- Update function documentation, examples, and vignettes.
- Document the bundled Staphylococcus aureus datasets.
- Improve package dependency and namespace declarations.
- Add regression tests for input validation, edge cases,
  dataset integrity, and output consistency.
