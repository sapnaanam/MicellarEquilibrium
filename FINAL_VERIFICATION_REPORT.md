# Numerical verification record

The corrected computations were executed in isolated CPython 3.12.14 on Windows with the versions in environment.txt. The seven scripts completed. All nonlinear fits reported success. This is a computational reproduction using synthetic settings. No experimental validation or global optimum certification follows.

| Test | Numerical evidence |
|---|---|
| Fixed aggregate | 1,000 checks, maximum relative mass residual 2.825 × 10⁻¹² or less |
| Illustrative physical limits | Six-mer and geometry tables agreed on replay. Maximum kinetic deviation below 2.4 × 10⁻¹¹ |
| Linked equilibrium | 375 states. Maximum absolute residuals below 9.26 × 10⁻¹⁵ M surfactant and 4.74 × 10⁻¹⁶ M drug. Fraction residual below 4.17 × 10⁻¹⁶ |
| Selection | 1,500 occupancy and 320 single-channel fits. Both AICc tables and selected errors checked |
| Spectral prediction | 32 fits. Maximum test RMSE change below 4.10 × 10⁻⁷ AU across executions. Best test family persisted in eight cases |
| Design | 48 fits. Median log errors 1.460663, 0.109385, 0.063931 and 0.037237 for UV, added onset, added free drug and all three |

For the high-noise fixed generator fitted with equal independent binding, the coefficient a differed by about 0.196 mM⁻¹ across numerical solutions. On the same data their training RMSEs differed by only 4.36 × 10⁻⁹ AU. The precise cause remains unresolved. Do not require identical coefficients as evidence of reproduction.

## Release verification

The supplied check_results.py independently evaluates the finite-sample penalty and recomputes medians from fitted parameters. It checks conservation residuals and compares the state and site optical equations. For the saved low-noise linked example it replaces nested bisection with scalar Brent roots and re-estimates the spectral coefficients on training conditions only. The maximum difference over 2,016 predictions was 3.797 × 10⁻⁹ AU or less. The 336 held-out readings yielded 0.002373651835 AU RMSE. No additional stochastic trials were needed to prepare the manuscript.


## Version 1.0.0 release checks

The finalized 12-page report and four-page standalone guide contain eleven and ten numbered equations respectively. Their PDF pages and the five individual vector figures were inspected. The report retains the approved scientific body and equation objects. Author and contact information were checked across document formats. The accompanying citation metadata passed the CFF 1.2.0 JSON schema check.

The release preserves the corrected CSV files, scientific scripts, figures and dependency pins byte for byte. No new stochastic data were generated for this release. Run check_results.py from the extracted package for numerical verification. The included SHA256SUMS covers all other distributed files. The archive checksum is distributed separately to avoid a circular dependency.
