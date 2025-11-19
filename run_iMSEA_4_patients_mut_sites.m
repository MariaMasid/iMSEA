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


%% % MUT all sites % %%
% load data and extract metabolic genes
load('./data/DGE_diff_sites_mut.mat')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_O_vs_MUT_A(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_O_vs_MUT_A(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_O_vs_MUT_A = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_B_vs_MUT_A(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_B_vs_MUT_A(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_B_vs_MUT_A = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_P_vs_MUT_A(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_P_vs_MUT_A(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_P_vs_MUT_A = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_UQ_vs_MUT_A(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_UQ_vs_MUT_A(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_UQ_vs_MUT_A = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_B_vs_MUT_O(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_B_vs_MUT_O(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_B_vs_MUT_O = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_P_vs_MUT_O(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_P_vs_MUT_O(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_P_vs_MUT_O = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_UQ_vs_MUT_O(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_UQ_vs_MUT_O(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_UQ_vs_MUT_O = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_P_vs_MUT_B(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_P_vs_MUT_B(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_P_vs_MUT_B = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_UQ_vs_MUT_B(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_UQ_vs_MUT_B(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_UQ_vs_MUT_B = expression_data_for_model;

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGE_MUT_UQ_vs_MUT_P(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGE_MUT_UQ_vs_MUT_P(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_UQ_vs_MUT_P = expression_data_for_model;


% run iMSEA metabolic state analysis:
parameters.project = 'BRCA1_ovarian_cancer_sites_MUT';
parameters.threshold = 1.2;
parameters.p_thr_values = [0.05,0.1,0.3];
parameters.conditions = {'MUT_A';'MUT_O';'MUT_B';'MUT_P';'MUT_UQ'};
parameters.d_lb = [90*24;90*24;90*24;90*24;90*24]; % doubling times from ...
parameters.d_ub = [75*24;75*24;75*24;75*24;75*24]; % doubling times from ...
parameters.ratios = {'MUT_O_vs_MUT_A';'MUT_B_vs_MUT_A';'MUT_P_vs_MUT_A';'MUT_UQ_vs_MUT_A';'MUT_B_vs_MUT_O';...
                     'MUT_P_vs_MUT_O';'MUT_UQ_vs_MUT_O';'MUT_P_vs_MUT_B';'MUT_UQ_vs_MUT_B';'MUT_UQ_vs_MUT_P'};
parameters.time_limit = 600;
parameters.num_alt = 1e4;

parameters.nWarmupPoints_per_rxn = 3;
parameters.nPointsPerFile = 2000;
parameters.nPointsReturned = 2000;
parameters.nStepsPerPoint = 500;

iMSEA_metabolic_state(model,expression_data_for_model_sites,parameters)



%% Postprocessing
% table FC reaction rates from flux samples by subsytems
project    = 'BRCA1_ovarian_cancer_UWB1289';
stats_type = 'mean';
wt_name    = 'WT_';
mut_name   = 'MUT_';
path_save  = './reaction_fluxes_subsystems_UWB1289.csv';

table_fluxes(project, stats_type, wt_name, mut_name, path_save)
