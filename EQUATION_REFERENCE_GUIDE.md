# MicellarEquilibrium: Mathematical Equation Reference Guide

**Sapna Anam** (sole and corresponding author)  
Colloidal and Computational Laboratory, Government College University Faisalabad, Pakistan.  
[sapnaanam46@gmail.com](mailto:sapnaanam46@gmail.com)  
[https://orcid.org/0009-0000-2861-7481](https://orcid.org/0009-0000-2861-7481)

**Version 1.0.0**  
Copyright © 2026 Sapna Anam. Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to the extent the author holds the applicable rights.

## 1. Linked binding and micellization equilibrium

This guide describes an ideal solution in which a drug can bind to surfactant monomers and to micelles. Given total surfactant and a dissolved dose, the model determines the free drug concentration, the aggregation state and the optical contributions. It assumes constant temperature, a single drug species, dilute ideal activities, unit aqueous volume fraction and one micelle size.

| Symbol | Definition | Unit |
|:------|:-------------------------------|:------|
| $x,D$ | Free and total dissolved drug | mM |
| $S,T$ | Monomeric and total surfactant, counted as units | mM |
| $M$ | Micelles, counted as aggregates | mM |
| $p,n$ | Surfactants and independent site pairs per micelle | Counts |
| $K_m,K_s,K_i$ | Monomer and two site association constants | mM$^{-1}$ |
| $K_0$ | Assembly constant of unliganded species | mM$^{1-p}$ |

Each monomer accepts one drug. A pair can be empty, singly occupied at either site, or doubly occupied. Summing its four statistical weights gives the binding polynomials

$$q=1+K_m x,\quad Q=1+a x+b x^2,\quad a=K_s+K_i,\quad b=\omega K_s K_i. \qquad (G1)$$

Here $a$ has units mM$^{-1}$ and $b$ has units mM$^{-2}$. The dimensionless factor $\omega=\exp[-J/(RT_{\mathrm{abs}})]$ uses molar interaction free energy $J$, gas constant $R$ and absolute temperature $T_{\mathrm{abs}}$ in consistent units. At $\omega=1$ the factors $(1+K_s x)$ and $(1+K_i x)$ multiply independently. The labels do not locate a drug inside a micelle.

<!--page-->

### 1.1 From state weights to conservation

For a state with $r$ drugs the weight is proportional to $x^r$. Multiplying its derivative by $x$ counts the drugs in that state. Dividing the sum of these contributions by the binding polynomial gives average uptake per monomer and per pair,

$$\mu=\frac{K_m x}{q},\qquad \nu=\frac{a x+2b x^2}{Q}. \qquad (G2)$$

The two in the numerator counts two drugs. For $b>0$ a pair saturates at two drugs. For $b=0$ and $a>0$ the limiting occupancy is one.

Let $s_0,m_0$ be the unliganded monomer and aggregate concentrations. With $m_0=K_0s_0^p$, $S=s_0q$ and $M=m_0Q^n$, elimination gives the linked equilibrium. Conservation then closes the model.

$$M=K_{\mathrm{eff}}S^p,\qquad K_{\mathrm{eff}}=K_0 Q^n/q^p. \qquad (G3)$$

$$T=S+pM,\qquad D=x+S\mu+nM\nu. \qquad (G4)$$

All terms in each balance have concentration units. Use one scale throughout. When converting M to mM, divide $a$ and the three affinities by 1,000 and $b$ by one million. Recompute $K_0$ from the drug-free threshold on page 3. Converting a mass concentration to micelle molarity also requires composition and aggregation information.

### 1.2 How to solve the balances

For each trial $x$ in $[0,D]$, solve $S+pK_{\mathrm{eff}}S^p=T$ on $[0,T]$. The left side increases strictly with $S$. Use that root to evaluate the drug inventory and adjust $x$ by bisection or a bracketed scalar solver.

At fixed $T$, write $L=n\nu-p\mu$. Differentiating the surfactant balance yields $dM/d\ln x=MSL/(S+p^2M)$. The derivative of mean pair occupancy with respect to $\ln x$ is the occupancy variance. Hence

$$\frac{dD}{d\ln x}=x+S\mu(1-\mu)+nM\,\mathrm{Var}(r)+\frac{MSL^2}{S+p^2M}. \qquad (G5)$$

This is positive for $T,x>0$. The inventory is zero at $x=0$ and at least the prescribed dose at $x=D$. One physical root follows. For zero surfactant set $x=D$. For zero dose set $x=0$. Parameter estimation can still have many solutions.

<!--page-->

## 2. Drug-dependent micellization onset

Choose an aggregate fraction $0<f<1$ and call the corresponding total surfactant concentration $C^*(x)$ in mM. The fraction counts surfactant units in micelles. At the crossing, $f=pM/C^*$, $S=(1-f)C^*$ and $M=fC^*/p$. Substitution in (G3) gives

$$(C^*)^{p-1}=\frac{f}{p(1-f)^p K_{\mathrm{eff}}}. \qquad (G6)$$

For $p>1$ and $K_0>0$, set $x=0$ so both binding polynomials equal one. This gives $K_0=f/[p(1-f)^p C^*(0)^{p-1}]$. Dividing the two threshold equations eliminates $K_0$.

$$\frac{C^*(x)}{C^*(0)}=\left(\frac{q^p}{Q^n}\right)^{1/(p-1)}. \qquad (G7)$$

Logarithmic differentiation gives $d\ln C^*/d\ln x=-L/(p-1)$. If one aggregate binds more drug than the $p$ monomers it replaces, $L>0$ and increasing free drug lowers the threshold. Equal weights $Q^n=q^p$ produce no shift. The slope of $\ln C^*$ against $x$ at zero is $(pK_m-na)/(p-1)$, which identifies only a combination of parameters.

### 2.1 Fixed dose versus fixed free drug

For a fixed total dose, use (G4) at the threshold. Find the crossing in the accessible range by solving

$$D=x+C^*(x)\left[(1-f)\mu+fn\nu/p\right]. \qquad (G8)$$

Evaluate (G7) at the resulting free concentration. Substituting total dose directly for $x$ ignores depletion. The uniqueness argument on page 2 concerns fixed $T$ and does not establish uniqueness of every experimental breakpoint.

### 2.2 Required measurements

Specify temperature, pH, ionic strength and surfactant composition. Determine aggregation number and the fraction assembled using complementary measurements such as calibrated scattering and a monomer assay. Establish $C^*(0)$ under the same conditions. Measure free drug at the crossing and propagate its uncertainty. The synthetic study used $f=0.1$ and $p=20$. An experimental critical micelle concentration obtained from a breakpoint requires calibration before it can represent this definition.

<!--page-->

## 3. State-specific spectroscopic response

Define three state concentrations in mM. $H$ counts occupied monomers, $U$ singly occupied pairs and $V$ doubly occupied pairs. The probabilities for the latter two are the corresponding weights in (G1) divided by $Q$.

$$H=S\mu,\qquad U=nM ax/Q,\qquad V=nM bx^2/Q. \qquad (G9)$$

Thus $D=x+H+U+2V$. Let $A_\lambda$ denote absorbance after a matched surfactant blank, $\ell$ the path length in cm and $\varepsilon_{w,\lambda}$ the free drug absorptivity in mM$^{-1}$ cm$^{-1}$. In a linear mixture each state contributes its concentration times its own absorptivity and path length. Subtracting an all-free reference at dose $D$ gives

$$\frac{A_\lambda-\ell\varepsilon_{w,\lambda}D}{\ell}=Hc_{H,\lambda}+Uc_{U,\lambda}+Vc_{V,\lambda}. \qquad (G10)$$

Each $c$ has the same units as absorptivity. Subtract one free-drug absorptivity for the monomer and single states, and two for the double state. Its whole contrast multiplies $V$ once. The programs absorb path length into the coefficients.

For additive per-drug contrasts $\delta_m,\delta_s,\delta_i$ at a given wavelength, $c_H=\delta_m$, $c_U=(K_s\delta_s+K_i\delta_i)/a$ for $a>0$, and $c_V=\delta_s+\delta_i$. Equal affinities then require $c_V=2c_U$. The spectral fits instead estimate separate state contrasts by linear least squares. Omit inactive states and check spectral rank and physical plausibility.

### 3.1 Measurement and inference limits

Collect drug-only calibration spectra, matched blanks and replicate spectra over crossed doses and surfactant concentrations. Check scattering and linearity. Measure free drug independently with recovery and membrane controls. Reserve whole dose series for prediction.

For any $0<t<a$, the choices $K_s=t$, $K_i=a-t$ and $\omega=b/[t(a-t)]$ preserve uptake. Only $4b/a^2>1$ excludes positive independent sites within this model, subject to uncertainty. The equations allocate dissolved drug. Absolute saturation solubility additionally requires a specified solid-phase equilibrium or independent saturation activity. The illustrations are synthetic and confer no claim of priority or experimental validation.

