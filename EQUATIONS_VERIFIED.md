# Corrected equations and interpretation • 13 December 2026

All concentrations in each equilibrium must share one molar scale. In the linked studies use mM, in unified_equilibrium.py use M. Temperature, ideal activities, one dissolved species, unit aqueous fraction, integer p > 1 surfactants per micelle and n independent identical pairs per micelle are assumed. J is a molar interaction free energy.

## Equilibrium

    ω = exp(−J/RT),  a = Ks + Ki,  b = ω Ks Ki
    q = 1 + Km x,   Q = 1 + a x + b x²
    μ = Km x/q,     ν = (a x + 2 b x²)/Q
    M = K₀ Sᵖ Qⁿ/qᵖ,   T = S + pM,   D = x + Sμ + nMν

Here x is free drug, S and M include all monomer and micelle states, T is total surfactant and D total dissolved drug. K₀ has units C^(1−p), affinities and a have C⁻¹ and b has C⁻². The monomer and aggregate state sums multiply their unliganded concentrations, yielding the same polynomials in aggregation and uptake. For ω=1 Q factors as (1+Ks x)(1+Ki x). At b>0 the high-x limit of ν is two, while b=0 and a>0 give one.

For fixed x the surfactant residual has derivative 1+p²K_eff S^(p−1)>0 and brackets its root on [0,T]. Let L=nν−pμ. Differentiating along fixed T gives dM/d ln x = MS L/(S+p²M). Differentiating normalized weights proportional to xʳ gives dν/d ln x=Var(r). Thus

    dD/d ln x = x + Sμ(1−μ) + nM Var(r) + MS L²/(S+p²M).

For x>0,T>0 this is strictly positive. Continuity and nonnegative bound inventory bracket the unique free concentration on [0,D]. At T=0, x=D. At D=0, x=0. This proof applies to the ideal coupled model and says nothing about uniqueness of fitted parameters.

## Measurement equation

For blank-corrected absorbance, path ℓ and free reference ℓεwD, define three concentrations of states

    H = Sμ,   U = nM a x/Q,   V = nM b x²/Q
    D = x + H + U + 2V
    (Aλ − ℓεw,λ D)/ℓ = H cH,λ + U cU,λ + V cV,λ .

The three wavelength-specific contrasts are relative to one free molecule for H,U and two for V. The scripts absorb path length into coefficients in AU per mM. The double-state column enters once with its entire contrast. Multiplying it by two again would double count. The linked and design fits profile three free coefficients per wavelength on training conditions. Drop inactive columns or use the minimum-norm solution for b=0. Signed contrasts do not ensure physically admissible absolute spectra.

Additive site optics are the special case cH=δm, cU=(Ksδs+Kiδi)/a and cV=δs+δi, with δ relative to free drug. For a=0 no occupied pair contributes. This yields the unified script numerator (Ksδs+Kiδi)x+b(δs+δi)x². At equal affinities additivity imposes cV=2cU. The linked generator uses distinct bands at 250 and 260 nm for U and V, so that constraint is intentionally absent from the reproduced fit. The label independent in these fits means equal independent binding with unrestricted state spectra. The fixed comparator suppresses linkage. The mass-based single-channel experiment uses A=9D+3(D−x) with a common per-drug contrast and fixed threshold. Do not pool its results with linked spectra.

## What is inferable?

Exact normalized occupancy versus known x gives ν=ax+(2b−a²)x²+O(x³), identifying a,b in principle. For any 0<t<a choose Ks=t, Ki=a−t, ω=b/[t(a−t)]. All such triples give identical totals, onset and unrestricted state responses. Independent positive sites exist at 0<γ=4b/a²≤1 by the quadratic discriminant. Equality need not establish independence. Only γ>1 excludes this independent family within the assumed model, subject to uncertainty. A quadratic win alone cannot establish interaction. Neither location nor sequential transfer follows from static spectra.

At f=pM/C* fixed in (0,1), K₀>0, substitute S=(1−f)C* to obtain

    C*(x)/C*(0) = (qᵖ/Qⁿ)^(1/(p−1)).
    d ln C*/dx at zero = (pKm−na)/(p−1).

The slope identifies one combination. At fixed total dose solve D=x+C*(x)[(1−f)μ+fnν/p] at the crossing. An experimental CMC depends on the observable and breakpoint method. Its equivalence to f=0.1 requires independent calibration. No solid-phase equilibrium is included.

