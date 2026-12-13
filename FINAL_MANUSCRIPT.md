# A Linked Equilibrium and Spectroscopic Framework for Micellar Drug Solubilization

**Exploratory Theoretical and Computational Research Report**

**Sapna Anam** (sole and corresponding author)  
Colloidal and Computational Laboratory, Government College University Faisalabad, Pakistan.  
[sapnaanam46@gmail.com](mailto:sapnaanam46@gmail.com)  
[https://orcid.org/0009-0000-2861-7481](https://orcid.org/0009-0000-2861-7481)

Version 1.0.0. Copyright © 2026 Sapna Anam. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Abstract

Models that predict absorbance accurately can still yield uncertain drug-binding parameters. We investigate which measurements constrain uptake when drug binding also changes surfactant assembly. A monomer binding polynomial and an aggregate polynomial determine the composition of a fixed-size micellar solution. The same state populations enter a drug balance, a fixed-fraction definition of aggregation onset and a wavelength-resolved observation equation. We derive a unique physical solution under ideal conditions and identify a continuum of microscopic parameters compatible with the same occupancy curve.

Synthetic tests distinguish prediction from parameter recovery. In one low-noise example, the linked quadratic fit predicted a reserved concentration series with a root mean square error of 0.002374 absorbance units, yet underestimated the monomer affinity by approximately 43%. Across 12 paired noise realizations, the median error in three log parameters fell from 1.460663 with spectra alone to 0.063931 with additional free-drug measurements and 0.037237 with both free-drug and onset measurements. These results depend on known aggregation properties and matched generating and fitting models. They motivate measuring free drug alongside spectra in a controlled pilot experiment. The framework allocates an existing dissolved dose. Predicting saturation solubility requires an additional equilibrium condition.

**Keywords**  Micellization, thermodynamic linkage, binding polynomial, absorption spectroscopy, parameter identifiability, experimental design

### Scope of evidence

All numerical observations are synthetic. No formulation-specific affinities, clinical effects or experimentally measured critical micelle concentrations are reported.

<!--page-->

## 1. Introduction

A drug can bind individual surfactant molecules as well as aggregates. If those states bind the drug with different affinities, changing the drug concentration can shift the assembly equilibrium. Treating the aggregation threshold as constant may then obscure the dependence one wishes to measure. Conversely, a sharp change in absorbance can arise from redistribution among states even when interactions between occupied sites are weak.

Benesi and Hildebrand [1] established a spectrophotometric approach to molecular association. Kawamura and colleagues [2] studied solute partition between water and micelles. Both perspectives remain relevant to drug–surfactant analysis below and above the critical micelle concentration (CMC) [3]. These treatments answer different questions about concentration and phase partitioning. We do not benchmark either historical equation here.

Binding potentials relate uptake to changes in equilibrium weights [4]. Cooperative micellar solubilization can also reflect solute-enhanced surfactant assembly [5]. Separately, equilibrium binding studies show why accurate response curves may leave microscopic constants underdetermined [6,7]. We use these established results to ask whether a common population model can connect three observables, and whether adding independent measurements improves parameter recovery.

![](figures/01_framework.png)

*Figure 1. Conceptual model. Free drug changes the weights of monomers and micelles. Both populations contribute to the optical response. U and V count single and double pair states. Each double state contributes two drugs to inventory.*

<!--page-->

## 2. Equilibrium framework

### 2.1 States and binding weights

Consider an ideal dilute solution at fixed temperature with one drug species, aqueous volume fraction approximated by unity and one aggregate size. Let $x$ and $D$ denote free and total dissolved drug. Let $S$ and $M$ denote concentrations of monomers and micelles summed over binding states. Total surfactant $T$ counts surfactant units. Each micelle contains $p>1$ units and $n$ independent, identical pairs of sites. We use mM unless otherwise indicated.

A monomer binds at most one drug. A pair has empty, two distinct singly occupied and doubly occupied states with weights $1$, $K_s x$, $K_i x$ and $\omega K_s K_i x^2$. Summation gives

$$q=1+K_m x,\qquad Q=1+a x+b x^2. \qquad (1)$$

$$a=K_s+K_i,\quad b=\omega K_s K_i,\quad \omega=\exp[-J/(RT_{\mathrm{abs}})]. \qquad (2)$$

Here $J$ is the molar interaction free energy, $R$ the gas constant and $T_{\mathrm{abs}}$ absolute temperature. The affinities and $a$ have units mM$^{-1}$ and $b$ has units mM$^{-2}$. The labels $s,i$ do not imply spatial localization. Logarithmic differentiation of the two sums gives mean uptake per monomer and per pair,

$$\mu=\frac{K_m x}{q},\qquad \nu=\frac{a x+2b x^2}{Q}. \qquad (3)$$

At $\omega=1$, $Q=(1+K_s x)(1+K_i x)$. Independent sites can have unequal affinities. For $b>0$, the high-concentration limit is two drugs per pair. With $b=0$ and $a>0$, it is one. A single drug moving between mutually exclusive states has a polynomial linear in $x$ and cannot generate the double-state term.

### 2.2 Linking assembly and uptake

Let $s_0$ and $m_0$ be unliganded concentrations with $m_0=K_0s_0^p$. Multiplication by the respective binding sums gives $S=s_0q$ and $M=m_0Q^n$. Eliminating the unliganded species yields

$$K_{\mathrm{eff}}=K_0 Q^n/q^p,\qquad M=K_{\mathrm{eff}}S^p. \qquad (4)$$

<!--page-->

### 2.3 Conservation and solution uniqueness

The units of $K_0$ are concentration raised to $1-p$. Counting surfactant units and drugs, respectively, gives

$$T=S+pM,\qquad D=x+S\mu+nM\nu. \qquad (5)$$

The logarithmic derivative of $K_{\mathrm{eff}}$ with respect to $x$ is $L=n\nu-p\mu$. Thus assembly is favored as free drug increases when an aggregate binds more drugs on average than the monomers from which it forms.

At fixed $x$, the surfactant residual increases with $S$ because its derivative is $1+p^2K_{\mathrm{eff}}S^{p-1}$. Its signs at zero and $T$ bracket one root. Along this solution at fixed $T$, differentiation gives $dM/d\ln x=MSL/(S+p^2M)$. Differentiating normalized pair weights proportional to $x^r$ gives $d\nu/d\ln x=\mathrm{Var}(r)$, where $r$ is occupancy. Consequently,

$$\frac{dD}{d\ln x}=x+S\mu(1-\mu)+nM\,\mathrm{Var}(r)+\frac{MSL^2}{S+p^2M}. \qquad (6)$$

For $x,T>0$ this derivative is positive. The inventory starts at zero and reaches at least the specified dose at $x=D$. There is exactly one physical solution in $[0,D]$. For $T=0$, $x=D$, and zero dose gives $x=0$. The last term in (6) accounts for surfactant redistribution.

![](figures/02_occupancy.png)

*Figure 2. Synthetic pair occupancy from the saved equilibrium grid. Points are ordered by free drug and connected within each interaction factor. The fixed site affinities are 0.20 and 0.08 mM$^{-1}$. The plotted range does not reach saturation.*

<!--page-->

## 3. Onset and identifiability

### 3.1 A conditional threshold for aggregation

Define $C^*$ as the value of $T$ at a specified aggregated fraction $0<f<1$. Substitution of $M=fC^*/p$ and $S=(1-f)C^*$ into (4) gives $(C^*)^{p-1}=f/[p(1-f)^p K_{\mathrm{eff}}]$. For $K_0>0$,

$$\frac{C^*(x)}{C^*(0)}=\left(\frac{q^p}{Q^n}\right)^{1/(p-1)},\qquad \frac{d\ln C^*}{d\ln x}=\frac{-L}{p-1}. \qquad (7)$$

The initial slope of $\ln C^*$ against $x$ identifies only $(pK_m-na)/(p-1)$. At fixed total dose, solve $D=x+C^*[(1-f)\mu+fn\nu/p]$ at the crossing. A measured CMC depends on the probe and breakpoint method. Identifying it with the chosen $f$ requires calibration.

![](figures/03_onset.png)

*Figure 3. Synthetic fixed-fraction onset at the free concentrations in Figure 2. Here $f=0.1$, $p=20$, $n=10$ and $K_m=0.02$ mM$^{-1}$. Each point is a conditional threshold at that free concentration, not a titration at constant total drug.*

### 3.2 What uptake can identify

With known capacity, the expansion $\nu=ax+(2b-a^2)x^2+\cdots$ determines $a,b$ in the ideal limit. Every $0<t<a$ gives the same uptake for $K_s=t$, $K_i=a-t$ and $\omega=b/[t(a-t)]$. Independent positive affinities are possible when $0<\gamma=4b/a^2\leq1$, by the quadratic discriminant. Only $\gamma>1$ excludes that class, conditional on the model and uncertainty. Uniqueness of the solution in (6) does not establish uniqueness of the fitted constants.


<!--page-->

## 4. State-specific spectroscopy

After matched surfactant blank subtraction, write the concentrations of occupied monomers, singly occupied pairs and doubly occupied pairs as

$$H=S\mu,\qquad U=nM ax/Q,\qquad V=nM bx^2/Q. \qquad (8)$$

The inventory is $D=x+H+U+2V$. For path length $\ell$ in cm and free-drug absorptivity $\varepsilon_{w,\lambda}$, subtract the signal of an all-free reference at dose $D$. Linear optical mixing gives

$$\frac{A_\lambda-\ell\varepsilon_{w,\lambda}D}{\ell}=Hc_{H,\lambda}+Uc_{U,\lambda}+Vc_{V,\lambda}. \qquad (9)$$

The contrasts have units mM$^{-1}$ cm$^{-1}$. The reference subtracts one free drug for $H,U$ and two for $V$. Each double state enters (9) once with its entire contrast. Under additive site optics the contrasts reduce to $\delta_m$, $(K_s\delta_s+K_i\delta_i)/a$ and $\delta_s+\delta_i$, where each $\delta$ is a per-drug contrast at that wavelength. For equal affinities this imposes $c_V=2c_U$.

The linked spectral fits allow separate single- and double-state spectra, even with independent binding. They absorb path length into coefficients and estimate them by linear least squares on training data at each trial equilibrium. A zero column carries no information. With freely adjusted state spectra the microscopic ambiguity in Section 3 persists across wavelengths.

## 5. Computational methods

We used CPython 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3. Stochastic scripts used seed 42. A 375-state check crossed 25 surfactant concentrations (1–25 mM), five drug doses (0–3 mM) and three interaction factors. Its internal unit was mol/L. Scalar bracketed roots solved both balances. The linked spectral scripts used 28 nested bisection iterations at each level, with $p=20$, $n=10$ and $C^*(0)=8$ mM at $f=0.1$.

The maximum absolute balance discrepancies were $9.25\times10^{-15}$ M for surfactant and $4.74\times10^{-16}$ M or less for drug. Site-additive and equivalent state optical expressions agreed within $3.34\times10^{-16}$ absorbance units (AU). These checks test arithmetic under the specified equations.

<!--page-->

## 6. Model selection in synthetic data

### 6.1 Scoring and occupancy

We fitted three occupancy models to 24 of 36 logarithmically spaced free concentrations from 0.02 to 30 mM, reserving every third level. Models used $b=0$, $b=a^2/4$ or unrestricted positive $b$. For each generator and noise level we used 50 independent realizations. With training residual sum of squares RSS, $N$ training observations and $d$ fitted mean parameters, we estimated a common Gaussian residual variance and counted $k=d+1$ parameters [8].

$$\mathrm{AICc}=N\ln(\mathrm{RSS}/N)+2k+\frac{2k(k+1)}{N-k-1}. \qquad (10)$$

The omitted likelihood constant is common within each dataset. We minimized this score on training observations only. Its small-sample correction is approximate for nonlinear fits and near parameter boundaries.

**Table 1. Quadratic selections out of 50 synthetic datasets per cell**

| Generating pair model | SD 0.01 | SD 0.05 |
|:------------------------|--------:|--------:|
| Single site | 0 | 2 |
| Equal independent | 8 | 10 |
| Unequal independent | 50 | 13 |
| Positive interaction | 50 | 50 |
| Negative interaction | 50 | 50 |

All generators used $a=0.28$ mM$^{-1}$. The unequal independent generator had $b=0.016$ mM$^{-2}$. The interacting generators multiplied this value by 6 or 0.3. The quadratic won 283 of 500 comparisons. Its selection in all low-noise unequal-independent cases illustrates why a quadratic win cannot diagnose interaction. The equal-site restriction forces $b=0.0196$ mM$^{-2}$, excluding the generating unequal-site response.

### 6.2 Separate single-channel test

An effective mass model used aggregated surfactant $\max(T_{\mathrm{mass}}-0.5,0)$ in g/L, capacity 0.12 mmol pairs/g and response $9D+3(D-x)$ in AU for mM drug. Four generators each supplied 20 datasets with noise SD 0.002 AU. We trained on 130 observations and reserved the 40 µM series. The selected family matched 75 of 80 generators. Five equal-independent datasets selected the quadratic. Known optical contrast and this fixed threshold limit comparison with the molar linked experiments.

<!--page-->

## 7. Prediction of held-out spectra

The spectral experiment crossed 16 surfactant concentrations (0–20 mM) with six drug doses (0.05, 0.15, 0.4, 1, 2 and 4 mM). Each spectrum contained 21 wavelengths from 220 to 320 nm. We fitted 80 conditions and reserved all 16 spectra at 1 mM. Independent Gaussian point noise of SD $\sigma$ was supplemented by a shared offset of SD $\sigma/2$ per spectrum.

Four generators and two noise levels gave eight datasets. Each was fitted with a linked single-site, equal-independent, linked quadratic and fixed-aggregation model. The last model holds the assembly constant at its drug-free value. Table 2 isolates the quadratic generator with $(K_m,a,b)=(0.08,0.7,0.6)$ in mM-based units.

**Table 2. Held-out synthetic spectral RMSE in AU for quadratic truth**

| Fitted model | SD 0.002 AU | SD 0.008 AU |
|:---------------------|---------:|---------:|
| Linked single | 0.007463 | 0.011599 |
| Equal independent | 0.002552 | 0.009115 |
| Linked quadratic | 0.002374 | 0.009157 |
| Fixed aggregation | 0.005424 | 0.009754 |

![](figures/04_spectra.png)

*Figure 4. Synthetic held-out spectra at three total surfactant concentrations, with noisy samples (symbols), fitted predictions (lines) and sample minus prediction (lower panel, milli-absorbance units). The low-noise quadratic fit gave 0.002374 AU RMSE over all 336 held-out readings. An independent scalar-root reconstruction differed from the fitted predictions by at most $3.80\times10^{-9}$ AU.*

<!--page-->

## 8. Measurement design and parameter recovery

We reused the linked quadratic parameter settings in a separate synthetic design test. Each of 12 paired repeats shared one set of training spectra across four designs. Spectral noise was independent with SD 0.008 AU. Added measurements comprised 15 free concentrations with SD 0.02 mM, six onset values with SD 0.1 mM at known free concentrations, or both. Each residual was divided by its assumed SD. The free spectrum, aggregation number, pair count and drug-free onset were fixed.

For $\theta=(K_m,a,b)$ we calculated a dimensionless error for each fit,

$$E=\sqrt{\frac{1}{3}\sum_{j=1}^3\left[\ln(\hat\theta_j/\theta_j)\right]^2}. \qquad (11)$$

![](figures/05_recovery.png)

*Figure 5. Synthetic log-parameter error on a logarithmic axis. Thin lines connect the same noise realization across designs. Diamonds mark the medians. Each point summarizes three fitted equilibrium coefficients.*

The reproduced medians were 1.460663 for UV alone, 0.109385 with onset, 0.063931 with free drug and 0.037237 with all measurements. Free-drug supplementation improved on UV alone in all 12 paired repeats. Onset supplementation improved 11 of 12. The combined design also improved all 12 relative to UV alone.

Direct measurements of $x$ constrain the amount bound without requiring an optical contrast for every bound state. An onset measurement instead constrains the relative statistical weights in (7). These complementary constraints help explain the lower combined median. The two additions use different numbers of measurements and no cost model. Their ordering cannot determine an optimal sampling budget.

<!--page-->

## 9. Discussion and limitations

The shared binding sums constrain two distinct processes. The double-state weight changes mean uptake at fixed aggregation, while the excess uptake $L$ determines whether drug favors assembly. An observed change in slope can therefore arise from redistribution between monomers and aggregates. Even a precisely measured onset shift need not reveal the sign of a site interaction.

Prediction provides a different test from recovery. In the low-noise linked quadratic fit, the estimated monomer affinity was 0.04563 mM$^{-1}$ against the generating 0.08 mM$^{-1}$. At higher noise the equal-independent fit had slightly smaller test error than the quadratic fit. One realization per spectral scenario and correlation among wavelengths preclude a general ranking.

### 9.1 Numerical sensitivity

Clean-environment reproduction preserved the lowest test-error family in all eight spectral cases. Across the 32 fits the maximum test RMSE difference was below $4.10\times10^{-7}$ AU. In the high-noise fixed-aggregation example fitted with equal-independent binding, two numerical solutions differed in $a$ by approximately 0.196 mM$^{-1}$. Evaluating both on the same data changed training RMSE by only $4.36\times10^{-9}$ AU. The exact source of the drift remains unresolved.

The linked and design studies used single-start bounded least squares in log parameters, with at most 35 and 40 function evaluations, respectively. All 32 spectral and 48 design fits reported success. This does not certify a global optimum. Unconstrained optical contrasts can absorb changes in equilibrium parameters and may produce unphysical absolute spectra. Confidence regions and sensitivity to starts remain open questions.

### 9.2 Physical scope

The model partitions a specified dissolved dose among solution states. To calculate saturation solubility one must additionally equate the drug chemical potential in solution with that of a specified solid phase, or supply an independently established saturation activity. Without that information the calculations do not quantify a formulation’s solubility enhancement.

Polydisperse aggregates, drug ionization, changing activity coefficients and scattering may invalidate the ideal equations. The design study used matched generation and estimation, an exactly known free spectrum and Gaussian errors that can produce negative free concentrations near zero. Its findings concern conditional recovery in that setting. The contribution is the testable integration of established relationships and the comparison of auxiliary measurements.

<!--page-->

## 10. Proposed experimental validation

Select a chemically defined surfactant and a specified drug form. Control temperature, ionic strength, pH and optical path length. Verify the free-drug calibration range, collect matched surfactant blanks and check for turbidity, precipitation and spectral drift. Prepare independent replicates on a crossed concentration grid spanning both sides of the aggregation region.

First establish drug-free aggregation and estimate aggregate size and fraction using complementary measurements, such as calibrated scattering and an independent monomer assay. Measure free drug at equilibrium with controls for recovery, membrane adsorption and micelle retention. Record the uncertainty of the free concentration used for each onset point. If only a breakpoint is available, report it separately from the fixed-fraction threshold.

Fit the training series jointly and reserve complete doses and separate preparations for prediction. Compare the measured shift in aggregate fraction with the one implied by independently measured uptake. A persistent discrepancy beyond measurement uncertainty would challenge the assumed binding states, ideality or constant aggregate size. A separate saturation study with characterized excess solid would be required to test solubility enhancement.

## 11. Conclusion

Using the same state weights in assembly, conservation and absorbance yields a unique ideal equilibrium for a specified dose while leaving microscopic affinities ambiguous. In the synthetic tests, strong spectral prediction coexisted with appreciable parameter error. Independent free-drug measurements consistently improved recovery of the reduced coefficients in the tested design. A pilot that measures free drug alongside spectra can test whether that advantage persists in a real system.

## Data and code availability

The accompanying release contains the analysis scripts, corrected synthetic results, figure sources, dependency pins and verification records. Candidate scores cover all 1,820 selection fits. The spectral files contain one full linked example and first-repeat single-channel examples. The scripts regenerate the remaining draws from their recorded seeds. No experimental observations were used. Original software is licensed under MIT. Original text, figures and synthetic data are licensed under CC BY 4.0 to the extent the author holds the rights.

<!--page-->

## Author contributions and declarations

**Contributions.** Sapna Anam is the sole human author and corresponding author. She reviewed and approved the manuscript, mathematical equations, computational results and limitations and accepts responsibility for the work.

**Funding.** This research received no external funding.

**Competing interests.** Sapna Anam declares no competing interests.

**AI assistance.** OpenAI ChatGPT and Codex assisted with mathematical formulation, generation and revision of simulation code, computational checks, literature searches, interpretation, figures and drafting. Sapna Anam approved this disclosure and the final report.

## References

[1] Benesi HA, Hildebrand JH. A spectrophotometric investigation of the interaction of iodine with aromatic hydrocarbons. J Am Chem Soc. 1949, 71, 2703–2707. [doi:10.1021/ja01176a030](https://doi.org/10.1021/ja01176a030)

[2] Kawamura H, et al. Partition coefficients of homologous ω-phenylalkanols between water and sodium dodecyl sulfate micelles. J Phys Chem. 1989, 93, 5536–5540. [doi:10.1021/j100351a042](https://doi.org/10.1021/j100351a042)

[3] Farkaš Agatić Z, Tepavčević V, Puača G, Poša M. Interaction of drug molecules with surfactants below (Benesi-Hildebrand equation) and above the critical micelle concentration (Kawamura equation). Int J Pharm. 2024, 665, 124675. [doi:10.1016/j.ijpharm.2024.124675](https://doi.org/10.1016/j.ijpharm.2024.124675)

[4] Wyman J. A group of thermodynamic potentials applicable to ligand binding by a polyfunctional macromolecule. Proc Natl Acad Sci USA. 1975, 72, 1464–1468. [doi:10.1073/pnas.72.4.1464](https://doi.org/10.1073/pnas.72.4.1464)

[5] Shimizu S, Matubayasi N. Cooperativity in micellar solubilization. Phys Chem Chem Phys. 2021, 23, 8705–8716. [doi:10.1039/D0CP06479C](https://doi.org/10.1039/D0CP06479C)

[6] Hines KE, Middendorf TR, Aldrich RW. Determination of parameter identifiability in nonlinear biophysical models: A Bayesian approach. J Gen Physiol. 2014, 143, 401–416. [doi:10.1085/jgp.201311116](https://doi.org/10.1085/jgp.201311116)

[7] Middendorf TR, Aldrich RW. Structural identifiability of equilibrium ligand-binding parameters. J Gen Physiol. 2017, 149, 105–119. [doi:10.1085/jgp.201611702](https://doi.org/10.1085/jgp.201611702)

[8] Hurvich CM, Tsai CL. Regression and time series model selection in small samples. Biometrika. 1989, 76, 297–307. [doi:10.1093/biomet/76.2.297](https://doi.org/10.1093/biomet/76.2.297)

