# A Linked Equilibrium and Spectroscopic Framework for Micellar Drug Solubilization

**Manuscript download.** Use the [verified MicellarEquilibrium v1.0.0 manuscript](https://github.com/sapnaanam/MicellarEquilibrium/releases/download/v1.0.0/FINAL_MANUSCRIPT.pdf). On 13 December 2026, the Zenodo record linked below served a different document under the filename `FINAL_MANUSCRIPT.pdf`. The equation guide matched this release.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25160071.svg)](https://doi.org/10.5281/zenodo.25160071)  
[Zenodo record for version 1.0.0](https://doi.org/10.5281/zenodo.25160071)

Exploratory Theoretical and Computational Research Report. Version 1.0.0.

**Sapna Anam** (sole and corresponding author)  
Colloidal and Computational Laboratory, Government College University Faisalabad, Pakistan.  
[sapnaanam46@gmail.com](mailto:sapnaanam46@gmail.com)  
[https://orcid.org/0009-0000-2861-7481](https://orcid.org/0009-0000-2861-7481)

See the [mathematical reference guide](EQUATION_REFERENCE_GUIDE.pdf) for a self-contained account of the three relationships. The guide and report are also available in Markdown and Word.

**Rights.** Copyright © 2026 Sapna Anam. [MIT](LICENSE-CODE.txt) covers original software. [CC BY 4.0](LICENSE-CONTENT.md) covers the original manuscript, guide, figures and synthetic data to the extent the author holds the applicable rights. Third-party terms remain in force.

**Citation.** Anam, S. (2026). A Linked Equilibrium and Spectroscopic Framework for Micellar Drug Solubilization (Version 1.0.0) [Report]. Zenodo. https://doi.org/10.5281/zenodo.25160071

**Integrity.** SHA256SUMS records the hash of each distributed file except itself. Check it before regenerating outputs in a separate working copy.

Read [the report](FINAL_MANUSCRIPT.pdf), [editable manuscript](FINAL_MANUSCRIPT.docx) or [Markdown source](FINAL_MANUSCRIPT.md). All observations are synthetic. The model allocates dissolved drug. Independent free-drug observations reduced parameter error across all 12 paired design repeats under the specified assumptions.

## Reproduce locally

Extract the entire archive. Use CPython 3.12 in a new virtual environment. In Windows PowerShell from the extracted folder run

    python -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r requirements.txt
    .\.venv\Scripts\python.exe -I check_results.py
    .\.venv\Scripts\python.exe -I make_figures.py

The check reads the supplied CSV files and reconstructs the linked example with scalar roots. It tests the verified release values, so a later refit on different hardware may require inspecting deviations. Figures use only existing data and overwrite figure exports. View the vector PDF or 450 dpi PNG files in figures/. The first diagram is conceptual.

For optional full regeneration work in a second copy. Run the environment's Python with `-I run_all.py`. This executes seven scripts with one OpenBLAS thread each, writes logs and replaces result tables. The fixed verification reference optical_coefficients.csv belongs to the original scalar reconstruction. Compare regenerated fits against the preserved snapshot before drawing conclusions. Numerical sensitivity can cause small differences. See [verification](FINAL_VERIFICATION_REPORT.md).

## Data map

All experiment paths are under CORRECTED_RESULTS/.

- unified_equilibrium.py and unified_checks.csv contain the 375-state molar check. Multiply M units by 1,000 for mM plots. Pair occupancy is the sum of the two bound-site columns divided by ten times micelle concentration.
- reduced_selection.py, scores.csv and reduced_selection.csv provide all occupancy fits and winners. The virtual_equation_test folder contains run.py, scores.csv, results.csv and first-repeat example data for a separate mass-based test.
- virtual_linked contains run.py, fits.csv and spectra.csv for the saved example. Test errors are in absorbance units. measurement_design contains run.py and 48 estimates in results.csv. Replicate numbers begin at zero. Seeds are 42 where randomness is used.
- model.py checks the fixed-micelle limit. physical.py and geometry.csv, kinetics.csv and linked.csv are separate illustrative tests. Do not combine their units or estimates with the primary studies.
- EQUATIONS_VERIFIED.md defines the model. SCIENTIFIC_CORRECTION_REPORT.md explains the scoring and optics. See CITATION.cff and ZENODO_METADATA.md for citation and deposit information.

