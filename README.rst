

.. image:: ./images/iMSEA_logo.png
   :alt: iMSEA workflow diagram
   :align: center
   :width: 50%


iMSEA: *in silico* Metabolic States and Enrichment Analysis
===========================================================

Overview
=========

iMSEA is a computational framework for identifying metabolic states and
performing metabolic-task enrichment analysis from omics data
and genome-scale metabolic models.


This repository contains the source code, metabolic models, input data,
and analysis scripts required to reproduce the analyses presented in the
associated manuscript. It includes four analysis workflows:

* UWB1289 ovarian cancer cell lines
* CCLE cell lines
* BRCA1-mutant versus BRCA1-wild-type-like patient tumors
* BRCA1-mutant-like patient tumors across metastatic sites


Citation
=========

If you use iMSEA or the data and models provided in this repository,
please cite:

Maria Masid, et al., *Computational Inference of Metabolic Programs:
A Case Study Analyzing the Effect of BRCA1 Loss*. bioRxiv (2025).

https://doi.org/10.1101/2025.11.18.689039



Repository contents
=======================

The main directories and files are:

`iMSEA <https://github.com/MariaMasid/imsea/tree/main/iMSEA>`_
Source code implementing iMSEA and associated analysis and
post-processing functions.

`models <https://github.com/MariaMasid/imsea/tree/main/models>`_
Metabolic models used in the analyses, including the
thermodynamically curated Recon 3D model and the redHUMAN-derived
ovarian cancer model.

`data <https://github.com/MariaMasid/imsea/tree/main/data>`_
Results from differential transcriptomic or proteomic analyses and other data required for the analyses.

``run_iMSEA_1_cellsUWB1289.m``
iMSEA analysis workflow for the UWB1289 ovarian cancer cell lines.

``run_iMSEA_2_CCLE.m``
iMSEA analysis workflow for the CCLE cell lines.

``run_iMSEA_3_patients_mut_vs_wt.m``
iMSEA analysis workflow comparing BRCA1-mutant and BRCA1-wild-type-like
patient tumors.

``run_iMSEA_4_patients_mut_sites.m``
iMSEA analysis workflow comparing BRCA1-mutant-like patient tumors across
metastatic sites.



System requirements
====================

Software requirements
---------------------

* MATLAB (tested with R2021b and R2023b; other versions may be compatible)

* IBM ILOG CPLEX Optimization Studio (tested with 12.10; available via the `IBM Academic initiative <https://developer.ibm.com/academic/>`_) 

* `matTFA <https://github.com/EPFL-LCSB/mattfa/>`_ toolbox, obtained from 
  its GitHub repository

* `Git LFS <https://git-lfs.github.com/>`_ (required to download large binary files) 


iMSEA has been tested on macOS. For other MATLAB, CPLEX, or operating system versions, please check the
compatibility requirements of the respective software.


Hardware requirements
---------------------

No non-standard hardware is required. The analyses were performed on a Mac Pro with a 28-core Intel Xeon W
processor and 192 GB RAM.



Installation guide
===================

1. Clone this repository::

       git clone https://github.com/MariaMasid/iMSEA.git

2. Enter the repository::

       cd iMSEA

3. Install and initialize Git LFS, then retrieve the large files::

       git lfs install
       git lfs pull

4. Install MATLAB.

5. Install IBM ILOG CPLEX Optimization Studio.

6. Clone the `matTFA <https://github.com/EPFL-LCSB/mattfa/>`_ toolbox from its GitHub repository.

7. Open the relevant ``run_iMSEA_*.m`` script and modify the paths to
   ``matTFA`` and CPLEX so that they correspond to the locations on your
   computer.

Typical installation and configuration time is approximately 15
minutes, excluding the time required to install MATLAB and CPLEX.


Demo: UWB1289 cell-line analysis
=================================

The recommended demonstration is the UWB1289 ovarian cancer cell-line
analysis. The repository already contains the metabolic models and input
data required for this analysis.

Before running the workflow, make sure that the paths to the local
``matTFA`` and CPLEX installations have been correctly configured in
``run_iMSEA_1_cellsUWB1289.m``.

Run the script from MATLAB::

    run_iMSEA_1_cellsUWB1289

The workflow infers metabolic states consistent with the expression data, 
generates minimal networks for the defined metabolic tasks, and performs 
flux-based metabolic-task enrichment analysis.


The UWB1289 analysis requires approximately 5 days on the hardware
described above and the parameters specified in the script.

Intermediate and final results will be generated in the
`output <https://github.com/MariaMasid/iMSEA/tree/main/output>`_ directory,
including reaction-flux tables, metabolic-state analysis results,
metabolic-task enrichment results, and minimal-network results.


Running iMSEA on your own data
===============================

To apply iMSEA to new data, provide the appropriate omics data and metabolic model and modify the corresponding script.

The analysis scripts included in the repository provide examples of how
input data are loaded and how iMSEA is executed. When adapting a script
to a new dataset, users should check:

* the path to the metabolic model;
* the path to the input data;
* the path to ``matTFA``;
* the path to CPLEX; and
* the parameters defining the analysis and comparison of interest.


Reproducing the manuscript analyses
====================================

The four ``run_iMSEA_*.m`` scripts correspond to the principal analyses
presented in the manuscript:

``run_iMSEA_1_cellsUWB1289.m``
    UWB1289 ovarian cancer cell-line analysis.

``run_iMSEA_2_CCLE.m``
    CCLE cell-line analysis.

``run_iMSEA_3_patients_mut_vs_wt.m``
    Comparison of BRCA1-mutant and BRCA1-wild-type-like patient tumors.

``run_iMSEA_4_patients_mut_sites.m``
    Analysis of BRCA1-mutant-like patient tumors across metastatic sites.

The models and input datasets required for these analyses are included in
the repository. Before running an analysis, configure the local paths to
the required MATLAB dependencies, ``matTFA``, and CPLEX in the
corresponding script. The analysis can then be executed by running the
relevant ``run_iMSEA_*.m`` file from MATLAB.



License
========

iMSEA is distributed under the Apache License 2.0. 
(See `LICENSE <https://github.com/MariaMasid/imsea/tree/main/LICENSE>`_ for the complete license text.)


