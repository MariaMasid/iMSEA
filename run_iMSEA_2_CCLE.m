%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  SCRIPT TO PROCESS THE DATA AMD PERFORM DATA INTEGRATION  %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear;clc;restoredefaultpath
addpath(genpath('/Users/maria/GIT_Folders/matTFA/'));
addpath(genpath('/Users/maria/Applications/IBM/ILOG/CPLEX_Studio1210/cplex/matlab'))
changeCobraSolver('cplex_direct', 'LP');
addpath(genpath('./'))


%% prep models for data integration
model_recon3 = load('./models/GEM_Recon3_thermocurated_redHUMAN.mat');
model_recon3 = model_recon3.model;
model_recon3 = genes_HGNC(model_recon3);
load('./data/thermoData_Recon3.mat');
load('./models/redCANCER_OC_08Aug2023_131854.mat');
model = removeLMPDrxns(redCANCER_OC_08Aug2023_131854);
model = TFAprepconv(model,thermoData_Recon3);
model = remove_cycling_tpt(model);
model = genes_redGEM(model);
model = genes_HGNC(model);
% define medium - open uptakes for RPMI and control secretions.
drains = extract_drains(model);[~,id] = ismember(drains,model.rxns);
model.lb(id(find(model.lb(id)>-100 & model.lb(id)<0))) = -1;
model.lb(find(ismember(model.rxns,'EX_glc_D_e'))) = -4;
model.ub(id(find(model.ub(id)<100 & model.ub(id)>0))) = 10;
model.ub(id(find(model.ub(id)==100))) = 1;
model.ub(id(find(model.lb(id)==-100))) = 100; % for inorganics

model = TFAprepconv(model,thermoData_Recon3);
solveTFAmodelCplex(model,30)


%% load data and extract metabolic genes
load('./data/DPA_CCLE_proteomics.mat')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(CCLE_proteomics(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(CCLE_proteomics(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_iMSEA.MUT_vs_WT = expression_data_for_model;


%% run iMSEA metabolic state analysis:
parameters.project = 'BRCA1_ovarian_cancer_CCLE';
parameters.threshold = 1.3;
parameters.p_thr_values = [0.05,0.1,0.3,0.5];
parameters.conditions = {'MUT';'WT'};
parameters.d_lb = [36;30]; % doubling times from a DelloRusso et al. Mol Cancer Res(2007)
parameters.d_ub = [15.3;20]; % doubling times from a DelloRusso et al. Mol Cancer Res(2007)
parameters.ratios = {'MUT_vs_WT'};
parameters.time_limit = 600;
parameters.num_alt = 1e4;

parameters.nWarmupPoints_per_rxn = 3;
parameters.nPointsPerFile = 2000;
parameters.nPointsReturned = 2000;
parameters.nStepsPerPoint = 500;

iMSEA_metabolic_state(model,expression_data_for_iMSEA,parameters)