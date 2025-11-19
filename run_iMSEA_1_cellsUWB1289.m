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
load('./data/DGE_genes_UWB1289.mat')

expression_data_for_model = {'geneHGNC' 'entrez ID' 'logFC' 'p-value'};
for i = 1:length(model_recon3.genesHGNC)
    ind = find(ismember(DEG_genes_MM(:,1),model_recon3.genesHGNC(i)));
    if ~isempty(ind) && ~isempty(model_recon3.genesHGNC{i})
        aa = [model_recon3.genesHGNC(i) model_recon3.genes(i) DEG_genes_MM(ind,[2 6])];
        expression_data_for_model = [expression_data_for_model; aa];
    end
end
expression_data_for_iMSEA.MUT_vs_WT = expression_data_for_model;


%% run iMSEA metabolic state analysis:
parameters.project = 'BRCA1_ovarian_cancer_UWB1289';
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


%% Post-processing
% 1. table consistency
[table, table_nums] = generate_table_consistency(parameters.project,parameters.p_thr_values);
% gene expression
cmap_custom = custom_color_clustergram('red-blue');
clustergram(cell2mat(expression_data_for_model(2:end,3)),'Cluster','Column','Colormap',cmap_custom,...
'RowLabels',expression_data_for_model(2:end,2),'ColumnLabels',{'gene expression'},'DisplayRange',5);

[rxnsGPR,rxnExp] = evaluateGPR(model,expression_data_for_model(2:end,2),cell2mat(expression_data_for_model(2:end,3)),@min,@max);
clustergram(rxnExp(find(~isnan(rxnExp))),'Cluster','Column','Colormap',cmap_custom,...
'RowLabels',rxnsGPR(find(~isnan(rxnExp))),'ColumnLabels',{'rxn expression'},'DisplayRange',5);

[rxnsGPR,rxnExp] = evaluateGPR(model_recon3,expression_data_for_model(2:end,2),cell2mat(expression_data_for_model(2:end,3)),@min,@max);
clustergram(rxnExp(find(~isnan(rxnExp))),'Cluster','Column','Colormap',cmap_custom,...
'RowLabels',rxnsGPR(find(~isnan(rxnExp))),'ColumnLabels',{'rxn expression'},'DisplayRange',5);

% 2. table FC reaction rates from flux samples by subsytems
project    = 'BRCA1_ovarian_cancer_UWB1289';
stats_type = 'mean';
wt_name    = 'WT_';
mut_name   = 'MUT_';
path_save  = './reaction_fluxes_subsystems_UWB1289.csv';

table_fluxes(project, stats_type, wt_name, mut_name, path_save)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% run iMSEA metabolic tasks enrichment analysis
parameters.project = 'BRCA1_ovarian_cancer_cellsUWB1289';
parameters.num_altMiNs = 100;
parameters.size_MiNs = 1.5;
parameters.time_limit = 900; %15min
parameters.CplexParameters = 'LCSBDefault';
parameters.metabolic_tasks = {'growth';'energy';'ros';'warburg effect';'glutamine addiction'};

load(['./output/',parameters.project,'/WS5_remi_model_for_sampling'],'model')

path_save = ['./output/',parameters.project,'/minea/OCmodel_UWB1289_smp1'];    
iMSEA_MTs_enrichment(model,parameters,path_save)



%% Post-processing

% 1. Table statistics MiNs
parameters.project = 'BRCA1_ovarian_cancer_cellsUWB1289';
tasks = {'protein_c';'lipid_c';'rna_c';'dna_c';'atp_c';'o2s_m';'h2o2_m';'lac_L_c';...
         'glu_L_c'};
minea_cond='OCmodel_UWB1289_smp1';
table = {'metabolic task' 'min' 'alternatives' 'hfr' 'perc hfr'};
for i = 1:length(tasks)
    load(['./output/',parameters.project,'/minea/',minea_cond,'/MiNs/table_MiNs_', tasks{i},'.mat'],'table_MiNs')
    size_min = [];
    for j = 1:length(table_MiNs{1,2})
        size_min(j,1) = length(table_MiNs{1,2}{j,1}(:,1));   
    end
    idx_min = find(size_min==min(size_min));
    hfr = table_MiNs{1,2}{idx_min(1),1}(:,1);
    for j=2:length(idx_min)
        hfr = intersect(hfr,table_MiNs{1,2}{idx_min(j),1}(:,1));
    end    

    table(i+1,1) = tasks(i);
    table(i+1,2) = num2cell(min(size_min));
    table(i+1,3) = {table_MiNs{1,2}(idx_min,1)}; 
    table(i+1,4) = {hfr};
    table(i+1,5) = num2cell(length(hfr)./min(size_min));
end


% 2. table alternatives for enrichment analysis
model_recon3 = load('./models/GEM_Recon3_thermocurated_redHUMAN.mat');
model_recon3 = model_recon3.model;
model_recon3 = genes_HGNC(model_recon3);

reactions = {'rxn_set','rxn'};
genes = {'gene_set','gene'};
for i = 2:size(table,1)  
    for j = 1:length(table{i,3})  
        % for reactions
        rxn_set_name = sprintf('%s_alt%d', table{i,1}, j);
        rxns = table{i,3}{j,1}(:,1);  
        
        for k = 1:length(rxns)
            reactions(end+1, :) = {rxn_set_name, rxns{k}};
        end
        
        % for genes
        for k = 1:length(rxns)
            genes_rxns = unique(model_recon3.genesHGNC(find(model_recon3.rxnGeneMat(find(ismember(model_recon3.rxns,rxns(k))),:))));
            
            for l = 1:length(genes_rxns)
                genes(end+1, :) = {rxn_set_name, genes_rxns{l}};
            end
        end
        
    end
end

%remove repeatitions in genes:

rowStrings = strcat(genes(:,1),'_',genes(:,2));
[~, idx] = unique(rowStrings,'stable');
genes = genes(idx,:);

writecell(reactions, ['./output/', parameters.project, '/minea/OCmodel_UWB1289_smp1/output_reactions.csv']);
writecell(genes, ['./output/', parameters.project, '/minea/OCmodel_UWB1289_smp1/output_genes.csv']);


% 3. Minimal network for ATP[c] production
load('./output/BRCA1_ovarian_cancer_cellsUWB1289/minea/OCmodel_UWB1289_smp1/MiNs/table_MiNs_atp_c.mat')
tt = table_MiNs{1,2}{2,1}(:,1); tt(end) = [];
[~,ii]=ismember(tt,model_recon3.rxns);
tt = [tt model_recon3.subSystems(ii)];
[~,ii]=ismember(tt(:,1),reactionfluxessubsystems(:,1));
tt = [{'reactions'} {'ratio fluxes'} {'subsystem'};tt(:,1) reactionfluxessubsystems(ii,2) tt(:,2) ];
writecell(tt, ['./output/', parameters.project, '/minea/OCmodel_UWB1289_smp1/output_min_atp.csv']);


