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
  - [Example results](#example-results)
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

The pre-release Windows GUI includes a histone H4 dataset with spectra, database search results and a preconfigured analysis. The example runs MS/MS deconvolution, direct IMP quantification and site-level analysis for one sample.

## Quick start

1. Open PTMdecoder and select **Load demo**. The analysis name changes to **Bundled demo**.
2. Under **Output directory**, select **Choose folder…** and pick an empty folder. Wait for **Inputs checked** under **MS/MS analysis**.

   ![Bundled histone H4 analysis with the output folder and input files for one run](images/PTMdecoder-screenshot.png)

3. Keep the default settings. Under **Run and results**, select **Save and run** and save the suggested `Bundled demo.ptmdecoder.json` file.
4. When the status reads **Completed**, expand **Reports from this run (4)** and open `merged_site_matrix_result.txt` under `Site`.

## Example results

The merged matrix contains 13 data rows and one sample column beside `Site_ID`. The row ending in `13; K_ac` reports a summed peak area of **207,039,590.42** (rounded) for peptidoforms acetylated at Lys13 of histone H4, using FASTA numbering.

# Documentation and data preparation

For your own data, see *Configuring an analysis* in the *PTMdecoder GUI User Guide*. It describes which analysis stages to enable for the files you have and the results you need.

[PTMdecoder_Preprocess](https://github.com/YanFuGroup/PTMdecoder_Preprocess) provides study-specific examples for converting Mascot DAT files and MaxQuant `msms.txt` into the peptide spectrum list and FDR-filtered identification table used by PTMdecoder.
