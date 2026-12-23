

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
and analysis scripts for a simplified demonstration of the workflow and
for reproducing the analyses presented in the associated manuscript.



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
Results from differential transcriptomic or proteomic analyses and 
other data required for the analyses.

`demo <demo/>`_: Reduced glycolysis demonstration, including synthetic
  input data, the main demo script, and reference figures.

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

* `matTFA <https://github.com/EPFL-LCSB/mattfa/>`_ toolbox, obtained from its GitHub repository

* `Git LFS <https://git-lfs.github.com/>`_ (required to download large binary files) 


iMSEA has been tested on macOS. For other MATLAB, CPLEX, or operating system versions, 
please check the compatibility requirements of the respective software.


Hardware requirements
---------------------

Computational requirements depend on the model and analysis. The
manuscript analyses were performed on a Mac Pro with a 28-core Intel
Xeon W processor and 192 GB RAM. The reduced glycolysis demo is provided
as a smaller starting example; it does not require reproducing the
full-scale analyses. No non-standard hardware is required.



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

6. Clone the `matTFA <https://github.com/EPFL-LCSB/mattfa/>`_ toolbox 
   from its GitHub repository.

7. Open the script you wish to run (``demo/run_iMSEA_demo.m`` for the
   demo or the corresponding ``run_iMSEA_*.m`` file for a manuscript
   analysis) and update the paths to matTFA and CPLEX for your local
   installation.

Typical repository setup and configuration time is approximately
15 minutes, excluding the time required to install MATLAB and CPLEX.



Quick start: Glycolysis demo
============================

The `glycolysis demo <demo/README.rst>`_ provides a compact
example of the iMSEA workflow using a reduced glycolysis model and
synthetic mutant-versus-wild-type gene-expression data.

The demo illustrates how differential gene-expression data are integrated
into a metabolic network to infer metabolic states and perform
flux-based metabolic-task enrichment analysis. It is intended to
demonstrate the methodology rather than provide biological predictions.

After completing the installation steps and configuring the local
paths to matTFA and CPLEX, open MATLAB, navigate to the ``demo/`` folder,
and run::

    run_iMSEA_demo

The script runs the complete example without requiring any additional
scripts to be launched manually. The demo takes approximately one minute 
to complete on the hardware described in the System requirements section. 
Runtime may vary depending on the hardware and solver configuration.

Generated results are saved in ``demo/output/``. Reference figures in 
``demo/reference_results/`` allow users to visually compare their outputs 
with the expected results.

See the `demo README <demo/README.rst>`_ for the model description, input
data, detailed instructions, expected outputs, and limitations.



Reproducing the manuscript analyses
====================================

The four ``run_iMSEA_*.m`` scripts at the repository root correspond
to the principal analyses presented in the manuscript:

* ``run_iMSEA_1_cellsUWB1289.m``: UWB1289 ovarian cancer cell-line
  analysis.
* ``run_iMSEA_2_CCLE.m``: CCLE cell-line analysis.
* ``run_iMSEA_3_patients_mut_vs_wt.m``: Comparison of BRCA1-mutant
  and BRCA1-wild-type-like patient tumors.
* ``run_iMSEA_4_patients_mut_sites.m``: Analysis of BRCA1-mutant-like
  patient tumors across metastatic sites.

The repository includes the metabolic models and input datasets needed
for these analyses. Configure the local dependency paths in the
corresponding script, then run it from MATLAB. The workflows infer
metabolic states consistent with the input omics data, identify minimal
networks for metabolic tasks, and perform flux-based metabolic-task
enrichment analysis.

These full-scale analyses are substantially more computationally demanding
than the glycolysis demo. For example, the UWB1289 analysis requires
approximately five days on the hardware described above with the
parameters specified in its script.

The workflows generate intermediate and final results in the local
``output/`` directory, including reaction-flux results, metabolic-state
analyses, metabolic-task enrichment results, and minimal-network results.




Running iMSEA on your own data
===============================

To apply iMSEA to a new dataset, provide an appropriate omics dataset
and metabolic model, and adapt one of the supplied analysis scripts.

When configuring a new analysis, check:

* the metabolic model and its gene-protein-reaction associations;
* the input data, including gene or protein identifiers and differential
  expression or abundance results;
* the paths to the model, data, matTFA, and CPLEX; and
* the parameters defining the constraints, metabolic tasks, and
  comparisons of interest.

The glycolysis demo provides a compact introduction to the workflow;
the manuscript scripts provide examples for larger models and real
omics datasets.



License
========

iMSEA is distributed under the Apache License 2.0. 
(See `LICENSE <https://github.com/MariaMasid/imsea/tree/main/LICENSE>`_ for 
the complete license text.)


