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


%% % MUT vs WT all sites % %%
load('./data/DGE_diff_sites_mut_vs_wt.mat','DGEmutvswtadnexa')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGEmutvswtadnexa(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGEmutvswtadnexa(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_A_vs_WT_A = expression_data_for_model;


load('./data/DGE_diff_sites_mut_vs_wt.mat','DGEmutvswtomentum')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGEmutvswtomentum(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGEmutvswtomentum(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_O_vs_WT_O = expression_data_for_model;


load('./data/DGE_diff_sites_mut_vs_wt.mat','DGEmutvswtbowel')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGEmutvswtbowel(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGEmutvswtbowel(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_B_vs_WT_B = expression_data_for_model;


load('./data/DGE_diff_sites_mut_vs_wt.mat','DGEmutvswtperitoneum')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGEmutvswtperitoneum(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGEmutvswtperitoneum(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_P_vs_WT_P = expression_data_for_model;


load('./data/DGE_diff_sites_mut_vs_wt.mat','DGEmutvswtuppQuad')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DGEmutvswtuppQuad(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) num2cell(mean(cell2mat(DGEmutvswtuppQuad(ind,[2 5])),1))];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_model_sites.MUT_UQ_vs_WT_UQ = expression_data_for_model;


conditions = {'MUT_A_vs_WT_A';'MUT_O_vs_WT_O';'MUT_B_vs_WT_B';'MUT_P_vs_WT_P';'MUT_UQ_vs_WT_UQ'};
p_thr_values.MUT_A_vs_WT_A = [0.05,0.1,0.3,0.5];
p_thr_values.MUT_O_vs_WT_O = [0.05,0.1,0.3,0.5];
p_thr_values.MUT_B_vs_WT_B = 0.05;
p_thr_values.MUT_P_vs_WT_P = [0.05,0.1,0.3];
p_thr_values.MUT_UQ_vs_WT_UQ = [0.05,0.1,0.3,0.5];

project.MUT_A_vs_WT_A = 'BRCA1_ovarian_cancer_patients_adnexa';
project.MUT_O_vs_WT_O = 'BRCA1_ovarian_cancer_patients_omentum';
project.MUT_B_vs_WT_B = 'BRCA1_ovarian_cancer_patients_bowel';
project.MUT_P_vs_WT_P = 'BRCA1_ovarian_cancer_patients_peritoneum';
project.MUT_UQ_vs_WT_UQ = 'BRCA1_ovarian_cancer_patients_uppQuad';


% run iMSEA metabolic state analysis:
for i = 1:length(conditions)
    clear expression_data_for_model
    parameters.project = project.(conditions{i});
    parameters.threshold = 1.2;
    parameters.p_thr_values = p_thr_values.(conditions{i});
    parameters.conditions = strsplit(conditions{i},'_vs_')';
    parameters.d_lb = [90*24;90*24]; % doubling times from ...
    parameters.d_ub = [75*24;75*24]; % doubling times from ...
    parameters.ratios = conditions{i};
    parameters.time_limit = 600;
    parameters.num_alt = 1e4;
    expression_data_for_model.(conditions{i}) = expression_data_for_model_sites.(conditions{i});
    
    parameters.nWarmupPoints_per_rxn = 3;
    parameters.nPointsPerFile = 2000;
    parameters.nPointsReturned = 2000;
    parameters.nStepsPerPoint = 500;
    iMSEA_metabolic_state(model,expression_data_for_model,parameters)
end