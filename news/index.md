# Changelog

## BBNI 0.3.0

- Fixed incorrect acceptance ratios in run_bbni() that made posterior
  edge probabilities inaccurate in earlier versions; results will differ
- Replaced the Metropolis-Hastings moves with a Gibbs update of each
  node’s parents and Boolean rule
- Deprecated prop.ratio, which no longer has any effect
- Fixed log_posterior to include the prior on Boolean rules
- Added a unit test comparing run_bbni() to exact posterior edge
  probabilities
- Pairs of genes are now resampled jointly, allowing edge directions to
  change and improving agreement among independent chains
- Time-series likelihoods now treat the initial observation consistently
- Improved input validation for run_bbni() and GenerateSample()
- Other bug fixes and improvements

## BBNI 0.2.3

CRAN release: 2026-11-03

- Added S3 methods (print, summary, plot) for a bbni class object as
  output
- Added robust validation to public interface function parameters
- Added robust unit tests, reaching over 95% code coverage
- Added documentation and examples for new S3 methods
- Updated vignette to reflect S3 method interface

## BBNI 0.2.2

CRAN release: 2026-08-19

- Fixed time-series effective sample size calculation and user-defined
  prop.ratio behavior
- Implemented posterior thinning in run_bbni() to align with original
  paper methodology and added trace display thinning in plot_trace()
- Removed bitops package dependency in favor of base R bitwise functions
- Improved performance via vectorization in check_ances_matrix() and
  ProposalConstruction()
- Fixed node/label scaling issues in plot_bbni() for custom gene names
- Expanded vignette with reproducible yeast analysis and clarified model
  assumptions

## BBNI 0.2.1

- Major performance optimization: ~14x speedup via vectorization in
  Error_LLH and implementing repeated Boolean matrix squaring in
  update_ancestor_matrix, keeping strict numerical equivalence with
  v0.1.1
- Vignette expanded and successfully compiled to demonstrate new
  independent (non-timeseries) mode and visualization features
- Real-world yeast dataset application realized in the vignette
- Minor code reformatting for readability

## BBNI 0.2.0

- Added new visualization functions: plot_bbni(), plot_trace(), and
  plot_network()
- Enhanced plot_bbni() to compare inferred networks against true
  networks and fixed a reversed edge direction bug
- Implemented independent (non-timeseries) mode across core algorithm
  and data generation functions
- Upgraded run_bbni() with a progress bar, MCMC summary, burn-in
  parameters, and posterior edge probabilities
- Optimized MCMC mixing with logic fixes to ProposalConstruction
- Added default parameters for key user-facing functions
- Significantly expanded documentation and examples across all primary
  functions
- Included public yeast dataset from original paper for user testing and
  for vignette

## BBNI 0.1.1

CRAN release: 2026-07-15

- Rewrote documentation, vignette, and README for clarity
- Reformatted code for readability
- Removed unused/dead code/comments
- Fixed spelling and minor typos

## BBNI 0.1.0

- Initial development version.
- Refactored legacy Bayesian Boolean Network Inference code into a
  modular, documented R package.
- Added
  [`run_bbni()`](https://anson-li8.github.io/BBNI/reference/run_bbni.md)
  as the primary user-facing function.
- Added a vignette demonstrating network recovery from simulated data.
- Added unit tests for core network-validity and likelihood functions.
