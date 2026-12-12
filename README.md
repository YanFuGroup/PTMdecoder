<div align="center">
<img src="images/PTMdecoder-logo.jpg" width="100px"/>
</div>

PTMdecoder is a software tool for discriminating and quantifying **isobaric modification peptidoforms (IMPs)** from multiplexed mass spectra in data-dependent acquisition (DDA) bottom-up proteomics. PTMdecoder imposes **no restrictions** on the type or number of peptidoforms, and requires no prior spectral library for individual peptidoforms. It delivers both the peptidoform- and site-level results, offering novel insights into protein modification states that are often overlooked by current proteomic data analysis workflows.

PTMdecoder can be used as a standalone executable, with GUI or command line.

Free for academic uses. Licensed under BSD-3-Clause-Clear license.

# Table of Contents
- [Features](#features)
- [Installation](#installation)
- [Getting Started](#getting-started)
- [Runnable Mascot Preprocess Example](docs/PREPROCESS_EXAMPLE.md)
- [Developer Notes](#developer-notes)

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

These steps apply to the pre-release Windows GUI with **Load demo** on the toolbar. The bundled histone H4 sample includes the spectra, identification files, protein database and analysis settings.

## Run the demo

1. Open PTMdecoder and select **Load demo**. The analysis name changes to **Bundled demo**.
2. Under **Output directory**, select **Choose folder…** and pick an empty folder. Wait for **Inputs checked** under **MS/MS analysis**. Expand **Input details** to see the sample.
3. Keep **Direct quantification** and **Site × sample matrix** selected. Under **Run and results**, select **Save and run** and save the suggested `Bundled demo.ptmdecoder.json` file. Use **Open analysis** to reopen it later.

![Bundled demo showing the selected output folder and the three input paths for one sample](images/PTMdecoder-screenshot.png)

## Inspect the results

When the status reads **Completed**, expand **Reports from this run (4)**. Open `Site/merged_site_matrix_result.txt` as a tab-delimited table. The demo produces 13 data rows and one sample column beside `Site_ID`. For example, the row ending in `13; K_ac` gives the abundance of peptidoforms carrying acetylated lysine at position 13 of histone H4.

Select **Open reports folder** to browse `Results`. The spectrum and peptidoform reports are under `MSMS` and `Peptidoform`. The two matrices under `Site` have the same values in this single-group example.

## Analyze your own data

Select **New analysis**. To run the same workflow with your own data, supply the following files and settings.

| GUI field | What to provide |
| --- | --- |
| **Spectrum directory** | Matching MGF, MS1 and MS2 files for each run, with the same filename stem. |
| **Peptide spectrum list** | The spectra selected for analysis, such as `pepSpecFile.txt`. |
| **FDR-filtered identification results** | The corresponding filtered identification table, such as `filtered_result_mascot.txt`. |

Under **Shared settings**, use the FASTA database, accession rule and modifications from your search. In **Site results**, enter the modifications of interest and their abbreviations.

See [PTMdecoder_Preprocess](https://github.com/YanFuGroup/PTMdecoder_Preprocess#output-files) for dataset-specific Mascot and MaxQuant preparation examples. For spectra converted with [pParse](https://pfind.net/software/pParse/index.html), check that each MGF filename matches the dataset name in both identification files.

# Developer Notes

Developer-facing architecture notes are kept under [docs](docs/README.md):

- [Architecture Overview](docs/ARCHITECTURE.md) explains the current workflow
  stages and class layers.
- [Class Guide](docs/CLASS_GUIDE.md) maps common maintenance tasks to the
  classes that own them.
- [Maintainer Guide](docs/MAINTAINER_GUIDE.md) records conventions for adding
  classes and keeping the documentation current.
- [Runnable Mascot Preprocess Example](docs/PREPROCESS_EXAMPLE.md) provides a
  fictional, tested call chain for the generic preprocess building blocks
  while keeping dataset-specific paths and rules in the analysis repository.
