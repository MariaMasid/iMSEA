function iMSEA_metabolic_state(model,expression_data_for_model,parameters)

%% use gene expression and GPR rules to identify deregulated reactions and
%% perform REMI for significant reactions

if ~exist(['./output/',parameters.project], 'dir')
   mkdir(['./output/',parameters.project])
end

if ~exist(['./output/',parameters.project,'/figures'], 'dir')
   mkdir(['./output/',parameters.project,'/figures'])
end

if ~exist(['./output/',parameters.project,'/samples'], 'dir')
   mkdir(['./output/',parameters.project,'/samples'])
end

threshold = parameters.threshold;
p_thr_values = parameters.p_thr_values;
d_time.lb = parameters.d_lb;
d_time.ub = parameters.d_ub;

time_limit = parameters.time_limit;
num_alt = parameters.num_alt;


%%

common_rxns_alt = {}; % initialize for first round  
for i = 1:length(p_thr_values)
    
    p_thr = p_thr_values(i);

    field_names = fieldnames(expression_data_for_model);

    for j = 1:numel(field_names)

        field_name = field_names{j};
        data = expression_data_for_model.(field_name);
        
        ind_signif_j = find((2.^(cell2mat(data(2:end,3))) >= threshold & cell2mat(data(2:end,4)) <= p_thr) | ...
                          (2.^(cell2mat(data(2:end,3))) <= 1/threshold & cell2mat(data(2:end,4)) <= p_thr)) + 1;
        
        FC_j = 2.^(cell2mat(data(ind_signif_j,3)));
        genes_j = data(ind_signif_j,2);
        if ~isempty(genes_j)
            [rxnsGPR, rxnExp] = evaluateGPR(model, genes_j, FC_j, @min, @max);
        %     [rxnsGPR,rxnExp] = evaluateGPR(model,genes,FC_MUTvsWT,@mean,@sum);
        
            ind_up = find(rxnExp >= threshold & ~isinf(rxnExp));
            ind_down = find(rxnExp <= (1/threshold) & rxnExp > 0 & ~isinf(rxnExp));
            
            rxns_dereg_j = rxnsGPR([ind_up; ind_down]);
            ratio_dereg_j = rxnExp([ind_up; ind_down]);
            
            ind_signif.(field_name) = ind_signif_j;
            FC_MUTvsWT.(field_name) = FC_j;
            genes.(field_name) = genes_j;
            rxns_dereg.(field_name) = rxns_dereg_j;
            ratio_dereg.(field_name) = ratio_dereg_j;
        end

    end

    path_to_save_alt = ['./output/',parameters.project,'/remi_alternatives_tGEX_',num2str(i),'.mat'];
    output_filename = ['WS1_build_REMImodel_signif_',num2str(i)];
    
    fprintf('%s %.2f\n','Building and solving REMI model for genes with p-value <',p_thr);
    [tGEX_model,common_rxns_alt] = build_and_solve_REMI_no_alt(model,parameters.conditions,rxns_dereg',ratio_dereg,common_rxns_alt,d_time,...
                                              path_to_save_alt,time_limit,num_alt,output_filename,parameters.project);

end

save(['./output/',parameters.project,'/WS2_remi_model'])

%% Analysis of metabolic state.
fprintf('%s\n','Starting analysis of metabolic state ...');

tGEX_model.f(find(tGEX_model.f)) = 0;
tGEX_model.f(find(ismember(tGEX_model.varNames,strcat(parameters.conditions,'_F_biomass')))) = 1;

sol = solveTFAmodelCplex(tGEX_model,time_limit*2);

max_obj=runTMinMax(tGEX_model,strcat(parameters.conditions,'_F_biomass'),time_limit);

for i = 1:length(parameters.conditions)
    fprintf('%s %d\n',['Max growth ', parameters.conditions{i},':'],max_obj(i,2));
end

max_ATPM=runTMinMax(tGEX_model,strcat(parameters.conditions,'_F_ATPM'),time_limit);

for i = 1:length(parameters.conditions)
    fprintf('%s %d\n',['Max ATPM ', parameters.conditions{i},':'],max_ATPM(i,2));
end

tGEX_model.var_lb(find(ismember(tGEX_model.varNames,strcat(parameters.conditions,'_F_biomass')))) = max_obj(:,1);
tGEX_model.var_ub(find(ismember(tGEX_model.varNames,strcat(parameters.conditions,'_F_biomass')))) = max_obj(:,2);

if contains(parameters.project,'BRCA1_ovarian_cancer')
    tGEX_model.var_lb(find(ismember(tGEX_model.varNames,strcat(parameters.conditions,'_F_ATPM'))))  = 1.07; % for cancer case obtained from ...
end

if isfield(parameters,'ATPM_lb')
    tGEX_model.var_lb(find(ismember(tGEX_model.varNames,strcat(parameters.conditions,'_F_ATPM'))))  = parameters.ATPM_lb;
end

sol = solveTFAmodelCplex(tGEX_model,time_limit);

if isempty(sol.x) || sol.val==0
    error('models do not grow with physiological data')
end

save(['./output/',parameters.project,'/WS3_remi_model'])

%% minmax analysis
fprintf('%s\n','Performing flux variability analysis ...');

minmax = run_minmax_iMSEA(model,tGEX_model,max_obj,common_rxns_alt,rxns_dereg,ratio_dereg,parameters,0);

save(['./output/',parameters.project,'/WS4_remi_minmax'])


% 
%% sampling
fprintf('%s\n','Sampling space of solutions');

%%
for i = 1:length(parameters.conditions)
    aux_mm = minmax.(['minmax_',parameters.conditions{i}]);
    aux_mm(find(abs(aux_mm(:,1))<1e-6),1) = 0;%zero values smaller than the FBA tolerance
    aux_mm(find(abs(aux_mm(:,2))<1e-6),2) = 0;
    minmax.(['minmax_',parameters.conditions{i}]) = aux_mm;
    
    models.(['model_' parameters.conditions{i}]) = model;
    models.(['model_' parameters.conditions{i}]).lb = minmax.(['minmax_',parameters.conditions{i}])(:,1);
    models.(['model_' parameters.conditions{i}]).ub = minmax.(['minmax_',parameters.conditions{i}])(:,2);

    sols.(['sol_' parameters.conditions{i}]) = solveFBAmodelCplex(models.(['model_' parameters.conditions{i}]));
end


% We build an FBA model for sampling, containing the ratio constraints for
% the consistent reactions from REMI.
model_remi = build_FBA_model_remi(models,rxns_dereg,ratio_dereg,common_rxns_alt,parameters.conditions,parameters.threshold);

% identify reactions consistent with expression ratios that are
% bidirectional (minmax =[-a,b], a,b>0)
bdrs_remi = find_bdrs_remi_rxns(models,common_rxns_alt,minmax,ratio_dereg);

options.nWarmupPoints = parameters.nWarmupPoints_per_rxn*length(model_remi.rxns);
options.nPointsPerFile = parameters.nPointsPerFile;
options.nPointsReturned = parameters.nPointsReturned;
options.nStepsPerPoint = parameters.nStepsPerPoint;

if ~isempty(bdrs_remi)
    % sample the subspaces associated to the reactions that are consistent
    % with the expression ratios and are bidirectional
    n_sel = floor(length(bdrs_remi)*0.1);
    random_sel = randperm(length(bdrs_remi),n_sel)';
    name_save_samples = ['./output/',parameters.project,'/samples/remi_samples_rxn'];
    
    save(['./output/',parameters.project,'/WS5_remi_model_for_sampling.mat'],'-v7.3');
    
    %%
    parfor d = 1:length(random_sel)
        
        obj_minmax = [-1,1];
        obj_minmax = obj_minmax(randi([1,2],1));
        model_sample = constrain_model_to_subspace(model_remi,bdrs_remi,random_sel(d),obj_minmax);
    
        if obj_minmax == -1
            path_samples = [name_save_samples,num2str(random_sel(d)),'_max']; % save with bdrs_remi(random_sel(d))?
        else
            path_samples = [name_save_samples,num2str(random_sel(d)),'_min'];
        end
    
        sampleCbModel_iMSEA(model_sample,path_samples,options);
    
    end
    
    %%
    % load samples and concatenate them
    files_samples = fullfile(['./output/',parameters.project,'/samples'], 'remi_samples_rxn*.mat');
    matFiles = dir(files_samples);
    
    samples = [];
    for k = 1:length(matFiles)
        baseFileName = matFiles(k).name;
        data = load(fullfile(['./output/',parameters.project,'/samples'], baseFileName));
        samples = [samples data.points];
    end
    clear data
    
    % identify if we have explored all the subspaces of the binary variables
    % with remi constraints
    [~,ii] = ismember(bdrs_remi,model_remi.rxns);
    table = [min(samples(ii,:),[],2) max(samples(ii,:),[],2)];
    table(:,3) = 1;
    table(find(table(:,1)<-1e-6 & table(:,2)>1e-6),3) = 2;
    clear samples
    
    bdrs_remi(find(table(:,3)==1))
    n_sel = find(table(:,3)==1);
    n_obj = ones(size(n_sel));
    n_obj(find(table(n_sel,3)==1 & table(n_sel,2)<-1e-6)) = -1;
    
    name_save_samples = ['./output/',parameters.project,'/samples/remi_samples_rxn'];
    
    parfor d = 1:length(n_sel)
        
        obj_minmax = n_obj(d);
        model_sample = constrain_model_to_subspace(model_remi,bdrs_remi,n_sel(d),obj_minmax);
    
        if obj_minmax == -1
            path_samples = [name_save_samples,num2str(n_sel(d)),'_max2'];
        else
            path_samples = [name_save_samples,num2str(n_sel(d)),'_min2'];
        end
    
        sampleCbModel_iMSEA(model_sample,path_samples,options);

    end

else
    save(['./output/',parameters.project,'/WS5_remi_model_for_sampling.mat'],'-v7.3');
    
    path_samples = ['./output/',parameters.project,'/samples/remi_samples_rxn'];
    sampleCbModel_iMSEA(model_remi,path_samples,options);
end

% save final samples:
files_samples = fullfile(['./output/',parameters.project,'/samples'], 'remi_samples_rxn*.mat');
matFiles = dir(files_samples);

samples = [];
for k = 1:length(matFiles)
    baseFileName = matFiles(k).name;
    data = load(fullfile(['./output/',parameters.project,'/samples'], baseFileName));
    samples = [samples data.points];
end

save(['./output/',parameters.project,'/samples/remi_model_and_samples.mat'],'samples','model_remi','-v7.3')

end


