

iMSEA demo
==================


Overview
---------

This folder contains a minimal example demonstrating the application of iMSEA to a simplified metabolic network. The demo uses a reduced glycolysis model and synthetic gene-expression data to illustrate the integration of differential gene expression data into a metabolic model to analyze metabolic states and perform flux-based metabolic task enrichment analysis.
The example is intended for methodological demonstration and reproducibility, rather than for drawing biological conclusions.


Requirements
-------------

Please refer to the main repository documentation for installation and dependency instructions.


How to Run
-----------

1. Clone or download the repository.
2. Ensure that the required dependencies are installed.
3. Open MATLAB and navigate to the demo folder.
4. Update the dependency paths in the main script (``run_iMSEA_demo.m``) to match your local installation of matTFA and CPLEX::
        
        addpath(genpath('/PATH/TO/dependency/'));

5. Run the main script::
        
        run_iMSEA_demo.m

This script executes the complete demo workflow. No additional scripts need to be run manually. Preserve the repository's directory structure so that the required model and data files can be located.


Demo Model
-----------

The demo uses a reduced 28-reaction glycolysis network derived from Recon3D, including core glycolytic reactions, lactate production and transport, exchange reactions, and the Rapoport–Luebering shunt.

A simplified biomass reaction and an NADH oxidation reaction were added to support the illustrative model setup. These additions do not represent a complete physiological description of biomass synthesis or cellular redox metabolism.

Input Data
-----------

The demo uses synthetic mutant-versus-wild-type (MUT vs WT) gene-expression data. The input data includes the following fields:

+--------------+------------------------------------------------------------+
| Field        | Description                                                |
+==============+============================================================+
| ``geneHGNC`` | HGNC gene symbol                                           |
+--------------+------------------------------------------------------------+
| ``entrezID`` | Gene identifier used to map genes to Recon 3D GPRs         |
+--------------+------------------------------------------------------------+
| ``logFC``    | Log fold change between MUT and WT                         |
+--------------+------------------------------------------------------------+
| ``p_value``  | Differential-expression p-value                            |
+--------------+------------------------------------------------------------+


The data are illustrative and are not derived from an experimental dataset. They are designed to demonstrate the integration of both upregulated and downregulated genes.


Expected Outputs
-----------------

Running ``run_iMSEA_demo.m`` generates the analysis results and visualizations, illustrating how gene-expression evidence informs reaction-level metabolic analysis.

All outputs are saved in the ``output/`` folder, including the resulting iMSEA model and associated samples, the minimal networks identified for each metabolic task, the generated figures, and all intermediate MATLAB workspaces. Reference results figures are provided in ``reference_results/`` to allow users to visually compare their outputs with the expected results.

The plotting functions were developed specifically for this demo. They are not general-purpose tools for reproducing figures from the iMSEA publication; users applying iMSEA to other models or datasets should develop or select visualizations suited to their analyses.


Limitations
------------

The simplified model and synthetic data are intended to demonstrate the workflow, not to provide experimentally validated predictions. Results should not be interpreted as quantitative predictions of cellular growth, glycolytic flux, or lactate production.


Citation
---------

If you use iMSEA, please cite the publication or preprint referenced in the main repository README.