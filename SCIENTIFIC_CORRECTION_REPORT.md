# Statistical and optical conventions

For each selection fit, count the unknown residual variance along with the d fitted curve parameters. With k=d+1 the convention in equation (10) is equivalent to N ln(RSS/N) + 2kN/(N−k−1). The selection scripts estimate variance from the training residuals. Generator noise is not used as a fixed likelihood variance. There are 24 training values in the normalized occupancy study and 130 in the mass-based single-channel study. Corrected results include 283 quadratic selections and 75 single-channel generator matches. The scores files retain all 1,820 corrected candidate fits.

Corrections to the variance convention affected four occupancy choices and no single-channel choices. Only current winners and current scores are distributed. No AICc ranking was performed for the linked multiwavelength fits.

A single double-state concentration represents two molecules in conservation but contributes one whole state contrast to absorbance. The unified check imposes additive molecular spectra. The linked fits allow free double-state contrasts. Equal independent binding alone does not impose optical additivity. The analytical distinction preserves the implemented generators. See EQUATIONS_VERIFIED.md.

