<div align="center">
<img src="images/PTMdecoder-logo.jpg" width="100px"/>
</div>

PTMdecoder is a software tool for discriminating and quantifying **isobaric modification peptidoforms (IMPs)** from multiplexed mass spectra in data-dependent acquisition (DDA) bottom-up proteomics. PTMdecoder imposes **no restrictions** on the type or number of peptidoforms, and requires no prior spectral library for individual peptidoforms. It delivers both the peptidoform- and site-level results, offering novel insights into protein modification states that are often overlooked by current proteomic data analysis workflows.

PTMdecoder can be used as a standalone executable, with GUI or command line.

Free for academic uses. Licensed under BSD-3-Clause-Clear license.

# Table of Contents
- [Features](#features)
- [Installation](#installation)
- [Getting started](#getting-started)
  - [Quick start](#quick-start)
  - [Analyze your own data](#analyze-your-own-data)
- [Documentation and data preparation](#documentation-and-data-preparation)

# Features

- **Accurate Discrimination and Quantification of IMPs** - High-confidence discrimination and accurate quantification of co-eluted IMPs​​ in multiplexed mass spectrometry data.
- **​Comprehensive IMP Enumeration** - Support of any user-specified PTM types under typical CID/HCD fragmentation rules, and automatical generation of ​all IMP candidates​ by enumerating PTM combinations, enabling systematic exploration.
- **Library-free Deconvolution** - No requirement of experimental or predicted spectra for individual IMPs, enabling cost-effective and flexible analysis.
- **Easy to Use** - User-friendly interface, built-in control-experiment comparisons, and visualization of XIC deconvolution results.

# Installation

**Hardware and OS requirements:** A computer with a 64-bit version Windows 10 (and above) is required to run PTMdecoder, and 16GB of RAM or more.

**Environment setup:** To use PTMdecoder, the user needs to download and install the **MATLAB Runtime R2022a (9.12)** from [MathWorks website](https://www.mathworks.com/products/compiler/matlab-runtime.html)

**Installation:** To install the compiled standalone software of PTMdecoder:

1. Download the installer `PTMdecoder Setup \<version>.exe`
2. Execute the installer and follow its instructions.

   You may see a Windows Defender Warning, since our installer is not digitally signed.
   
   Click on “More Info”, and then “Run anyways”.

   It takes a few seconds to complete the installation on a typical desktop computer.

# Getting started

The pre-release Windows GUI includes a histone H4 dataset from a single LC-MS/MS run. Several forms of the peptide `GKGGKGLGKGGAKR` carry acetylation at Lys13 (FASTA numbering) but differ at other sites. In this example, you will quantify these peptidoforms and see how their peak areas contribute to the acetylation signal at Lys13.

## Quick start

### Step 1. Prepare the input files

Open PTMdecoder and select **Load demo** to fill in the input paths and settings for **Bundled demo**. Review the first three inputs under **MS/MS analysis** and the FASTA database under **Shared settings**.

| GUI field | Demo input | Purpose |
| --- | --- | --- |
| **Spectrum directory** | `demo/spectra` | MGF spectra for MS/MS analysis and matching MS1 and MS2 files for quantification. |
| **Peptide spectrum list** | `pepSpecFile.txt` | Spectra to analyze, grouped by peptide sequence. |
| **FDR-filtered identification results** | `filtered_result_mascot.txt` | Peptide–spectrum matches (PSMs) that passed the false discovery rate filter. |
| **FASTA database** | `human_histone_H4_E_coli_comb_rev.fasta` | Protein sequences used in the database search. |

When **Inputs checked** appears, expand **Input details**. The **26 filtered PSMs** cover all **22 listed spectra** plus four additional spectra.

![Bundled demo showing the spectrum directory, identification files and counts for one run](images/PTMdecoder-screenshot.png)

### Step 2. Configure the analysis

Keep all three stages enabled to follow the signal from individual spectra to the modified site.

1. **MS/MS analysis** identifies the IMPs in each spectrum and estimates their relative abundances. In **Shared settings**, check that **Variable Modifications** includes `Acetyl[K]` for lysine acetylation. The demo uses a precursor tolerance of 10 ppm and a fragment tolerance of 0.02 Da.
2. Under **Peptidoform quantification**, keep **Direct quantification** selected for this single run. PTMdecoder integrates the peak area of each IMP’s extracted ion chromatogram.
3. Under **Site results**, keep **Site × sample matrix** selected to sum IMP peak areas by modification and site. In **Modifications of interest**, find `Acetyl` and its abbreviation `ac`. Leave **Exclude N-terminal methionine from site numbering** unchecked to count the initial methionine as residue 1.

![Site matrix settings for histone H4 with Acetyl abbreviated as ac and the initial methionine included in site numbering](images/PTMdecoder-site-results.png)

### Step 3. Run the analysis

1. Under **Output directory**, use **Choose folder…** to select an empty folder.
2. Under **Run and results**, select **Save and run**. Save the suggested `Bundled demo.ptmdecoder.json` file to start the analysis.
3. When the status reads **Completed**, expand **Reports from this run (4)**. You can also select **Open reports folder** to browse the files under `Results`.

To reuse the settings, select **Open analysis** and choose the saved JSON file. It stores the input paths, so keep the original files available.

### Step 4. Examine the results

Open these tab-delimited reports in the order of the analysis stages.

1. Under `MSMS`, open `report_msms.txt`. Find the first spectrum (marked `S`). The next three rows show the IMPs resolved from that spectrum and their relative abundances.
2. Under `Peptidoform`, open `report_peptide_all.txt` and search for `GLGK{Acetyl}`. The last K in `GLGK` is H4 Lys13. The seven matching IMPs each have an integrated peak area in the `Peak_area` column.
3. Under `Site`, open `merged_site_matrix_result.txt`. The matrix contains 13 data rows and one sample column beside `Site_ID`. Find the row ending in `13; K_ac`. Its value, **207,039,590.42** (rounded), is the sum of the seven peak areas.

This summed signal does not measure the fraction of H4 molecules acetylated at Lys13.

## Analyze your own data

Select **New analysis**, enter an **Analysis name** and choose a new output directory. To repeat the same analysis with your samples, keep all three stages enabled.

- Under **MS/MS analysis**, set **Spectrum directory** to the folder containing matching MGF, MS1 and MS2 files. Supply the spectrum list and filtered identification table from the same search. Check that both use the exact MGF filenames.
- Under **Shared settings**, select the FASTA database used for the search. Set **Accession Parse Rule** to match the protein identifiers in your identification table. Use the mass tolerances and all fixed and variable modifications from your search.
- Under **Site results**, select **Add from shared settings** and retain the modifications you want to report. Assign each an abbreviation and check the site numbering convention.

# Documentation and data preparation

For more information about PTMdecoder and more test data, please see [PTMdecoder website](http://fugroup.amss.ac.cn/software/PTMdecoder/PTMdecoder.html).

[PTMdecoder_Preprocess](https://github.com/YanFuGroup/PTMdecoder_Preprocess) provides study-specific examples for converting Mascot DAT files and MaxQuant `msms.txt` into the peptide spectrum list and FDR-filtered identification table used by PTMdecoder.
