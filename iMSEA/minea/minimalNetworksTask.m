function subnetworks = minimalNetworksTask(model,task_met,parameters,thermo_data,path_save)
% function to compute minimal networks for MiNEA Analysis
%
% INPUTS: - model:            tfa model with gene-rxn associations and HGNC ids
%         - task_met:         list of metabolites for minimal network
%         - num_alternatives: number of alternative minimal networks
%         - size_MiNs:        0.5 = Smin, 1.5 = Smin+1, 2.5 = Smin+2, ...
%         - time_limit:       time limit for the solver to compute alternatives
%         - CplexParameters:  'LCSBDefault' to use cplex with LCSB parameter set
%
% OUTPUTS: - subnetworks: structure with MiNs for the tasks

if ~exist([path_save,'/MiNs'], 'dir') %(['./output/',parameters.project,'/minea/MiNs'], 'dir')
   mkdir([path_save,'/MiNs']) %mkdir(['./output/',parameters.project,'/minea/MiNs'])
end

if ~exist([path_save,'/MiNEA_Table'], 'dir') %(['./output/',parameters.project,'/minea/MiNEA_Table'], 'dir')
   mkdir([path_save,'/MiNEA_Table']) %(['./output/',parameters.project,'/minea/MiNEA_Table'])
end

num_alternatives = parameters.num_altMiNs;
size_MiNs = parameters.size_MiNs;
time_limit = parameters.time_limit;
CplexParameters = parameters.CplexParameters;

    % add demand reaction for the task_met
    model = addThermoDemand(model,{task_met},thermo_data,[],1);
    model_aux = model;
    
    % zero biomass
    growth = solveTFAmodelCplex(model,30);
    growth = growth.val;

    biomass_name = model.rxns(find(model.c)); %get the biomass name for later
    model.var_lb(find(model.f)) = 0;
    model.var_ub(find(model.f)) = 0;
    model.f = zeros(length(model.varNames),1);
    
    max_task = runTMinMax(model,{strcat('NF_DM_',task_met)},30);
    max_task = max_task(2);
        
    % no forced lb
    ind_fr = getAllVar(model,{'F';'R'}); 
    model.var_lb(ind_fr) = 0;
    
    %create binary use variables
    ind_nf = getAllVar(model,{'NF'});
    ind_model_rxns = find(~ismember(model.varNames(ind_nf),biomass_name) & ...
                          ~ismember(model.varNames(ind_nf),strcat('DM_',task_met)));
    bfuse_names = strrep(model.varNames(ind_nf(ind_model_rxns)),'NF_','');

    for i=1:length(ind_model_rxns)
        model.varNames(length(model.varNames)+1) = strcat('BFUSE_', bfuse_names(i));
        model.var_ub(length(model.varNames)) = 1;
        model.var_lb(length(model.varNames)) = 0;
        model.vartypes(length(model.varNames)) = {'B'};
        model.f(length(model.varNames)) = 1; %this line makes objective function maximize BFUSE vars
    end
    
    ind_fu = getAllVar(model, {'FU'});
    ind_fu = ind_fu(ind_model_rxns);
    ind_bu = getAllVar(model, {'BU'});
    ind_bu = ind_bu(ind_model_rxns);
    
    % Add constraints ConstrBF_ : FUSE + BUSE + BFUSE < 1
    ind_bfuse=getAllVar(model, {'BFUSE'});
    [num_constr,~] = size(model.A);
    for i=1:length(ind_fu)
        model.rhs(num_constr+i,1) =  1;
        model.constraintNames{num_constr+i,1} = strcat('ConstrBF_',bfuse_names{i});
        model.constraintType{num_constr+i,1} = '<';
        model.A(num_constr+i,ind_bfuse(i)) = 1;
        model.A(num_constr+i, ind_fu(i)) = 1;
        model.A(num_constr+i, ind_bu(i)) = 1;
    end
    
    ind_f= getAllVar(model, {'F'});
    ind_f = ind_f(ind_model_rxns);
    ind_r = getAllVar(model, {'R'});
    ind_r = ind_r(ind_model_rxns);

    
    % ask for production of the metabolite asociated to the MT
    model.var_ub(find(ismember(model.varNames,strcat('R_DM_',task_met)))) = 0;
    model.var_ub(find(ismember(model.varNames,strcat('F_DM_',task_met)))) = 100;
    model.var_lb(find(ismember(model.varNames,strcat('F_DM_',task_met)))) = 0.9*max_task;%floor(max_task*1000)/1000;

    if strcmp(task_met,'atp_c') || strcmp(task_met,'atp_m')
        max_task_atps = runTMinMax(model,{'NF_ATPS4mi'},30);
        max_task_atps = max_task_atps(2);
        model.var_lb(find(ismember(model.varNames,'F_ATPS4mi'))) = 0.9*max_task_atps;
    end
    
    sol = solveTFAmodelCplex(model,time_limit);
  
    
   % 1. Get the candidate optimum from the solver
    obj_val = sum(sol.x(ind_bfuse));   % number of inactive reactions (BFUSE=1)

    % 2. Try to enforce one more inactive reaction: sum(BFUSE) >= obj_val + 1
    [num_cons, num_vars] = size(model.A);
    mat = zeros(1, num_vars);
    mat(ind_bfuse) = 1;

    model_test = model; % copy
    model_test.A(num_cons+1,:)            = mat;
    model_test.constraintNames{num_cons+1}= 'TestMoreBFUSE';
    model_test.constraintType{num_cons+1} = '>';
    model_test.rhs(num_cons+1)            = obj_val + 0.5;  % strict ≥ obj+1

    % 3. Solve feasibility problem (no objective, or keep same objective)
    model_test.f(:) = 0;
    sol_test = solveTFAmodelCplex(model_test, time_limit);

    
    
    
    
    
    
    
    
    
    
    
    
    %%
    % extract active reactions
    bfuse = sol.x(ind_bfuse);
    rxnsBFUSE = find(bfuse < 0.01);
    
    rxnNames = model.varNames(ind_bfuse(rxnsBFUSE));
    rxnNames = strrep(rxnNames, 'BFUSE_', '');
    ba = ismember(rxnNames, model.rxns);
    if sum(ba) == length(ba)
        rxnFormulas = printRxnFormula(model, rxnNames, false);
        table = [rxnNames rxnFormulas];
    end
    
    path_save_alt = [path_save, '/alternatives_',task_met];
    DPs = findAltMinea(model,num_alternatives,size_MiNs,ind_bfuse,sol,path_save_alt,CplexParameters,time_limit);
    other_rxns = model.rxns(ind_model_rxns);
    for j = 1:size(DPs,2)     
        this_dp = DPs(:,j);
        id_rxns = find(this_dp(ind_bfuse)<0.1);
        rxnNames = other_rxns(id_rxns);
        [~,id_rxns] = ismember(rxnNames,model.rxns);
        rxnFormulas = printRxnFormula(model, model.rxns(id_rxns), false);
        table = [rxnNames rxnFormulas];
        subnetworks{j,1} = table;
    end

    table_MiNs = [{task_met} {subnetworks}];
    save(strcat(path_save,'/MiNs/table_MiNs_',task_met,'.mat'),'table_MiNs')
end
