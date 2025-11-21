

.. image:: ./images/iMSEA_logo.png
   :alt: iMSEA workflow diagram
   :align: center
   :width: 50%


iMSEA: *in silico* Metabolic States and Enrichment Analysis
===========================================================

iMSEA is a computational framework for reconstructing context-specific metabolic networks, inferring *in silico* metabolic states from transcriptomics data, and performing enrichment analysis of metabolic tasks.  
This repository provides the full codebase, models, and datasets used in the study:

**"Computational Inference of Metabolic Programs: A Case Study Analyzing the Effect of BRCA1 Loss"** by Masid et al.


Citation
------------------------------------------------------------
*Computational Inference of Metabolic Programs: A Case Study Analyzing the Effect of BRCA1 Loss*.
Maria Masid, Ioanna A. Rota, David Barras, Flavia De Carlo, Pierpaolo Ginefra, Mathieu Desbuisson, Yaquelin Ortiz-Miranda, Dmitriy Zamarin, Sohrab P. Shah, Nicola Vannini, George Coukos, Denarda Dangaj-Laniti, Vassily Hatzimanikatis.
bioRxiv doi: https://doi.org/10.1101/2025.11.18.689039



Requirements
------------------------------------------------------------

**Dependencies** 

- `matTFA <https://github.com/EPFL-LCSB/mattfa/>`_ toolbox 
- `Git LFS <https://git-lfs.github.com/>`_ (required to download large binary files) 

**Software** 

- MATLAB (tested with 2021b; other versions may be compatible) 
- IBM CPLEX (tested with 12.10; available via the `IBM Academic initiative <https://developer.ibm.com/academic/>`_) 

Please ensure MATLAB, CPLEX, and your operating system are compatible according to IBM’s official specifications: https://www.ibm.com/software/reports/compatibility/clarity/index.html



Usage
-----------------------------------------------------------------
1. Place the metabolic model into the `models <https://github.com/MariaMasid/imsea/tree/master/models>`_ folder or specify its location in the ``run_iMSEA`` file. 
2. Place the differential gene expression data into the `data <https://github.com/MariaMasid/imsea/tree/master/data>`_ folder or specify its location in the ``run_iMSEA`` file. 
3. Set paths and iMSEA parameters in the ``run_iMSEA`` file. 
4. Run the ``run_iMSEA`` file. 
5. Outputs will be placed into the `outputs <https://github.com/MariaMasid/imsea/tree/master/outputs>`_ folder in the corresponding *project_name* folder. 
6. Postprocessing and analysis.



License
------------------------------------------------------------------------------
This repository is licensed under the Apache License 2.0.  
See the `LICENSE <https://github.com/MariaMasid/imsea/tree/master/LICENSE>`_ file for details.


