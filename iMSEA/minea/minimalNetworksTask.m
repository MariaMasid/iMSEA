function subnetworks = minimalNetworksTask(model,task,parameters,thermo_data,path_save)

    if ~exist([path_save,'/MiNs'], 'dir')
       mkdir([path_save,'/MiNs'])
    end
    
    
    num_alternatives = parameters.num_altMiNs;
    size_MiNs = parameters.size_MiNs;
    time_limit = parameters.time_limit;
    CplexParameters = parameters.CplexParameters;
    perc_task = parameters.perc_task;

    % Set properly the desired parameters for cplex LP and MILP
    [mipTolInt, scalPar, feasTol, emphPar] = setCplexParamHelper(CplexParameters);

    if ismember(task, model.mets) 
    
        % add demand reaction for the task_met
        model = addThermoDemand(model,{task},thermo_data,[],1);
    
        % set lb=0 for all reactions to avoid forced fluxes
        ind_fr = getAllVar(model,{'F';'R'}); 
        model.var_lb(ind_fr) = 0;
    
        % remove objective
        model.f = zeros(length(model.varNames),1);
        
        % find max task production
        model_aux = model;
        model_aux.f(find(ismember(model_aux.varNames, strcat('NF_DM_',task))))=1;
        max_task = solveTFAmodelCplex(model_aux,time_limit);
        max_task = max_task.val;
    
        % ask for production of the metabolite asociated to the MT
        model.var_ub(find(ismember(model.varNames,strcat('R_DM_',task)))) = 0;
        model.var_lb(find(ismember(model.varNames,strcat('F_DM_',task)))) = perc_task*max_task;
        model.var_ub(find(ismember(model.varNames,strcat('F_DM_',task)))) = ceil(max_task);

    elseif ismember(task, model.rxns) 
        %! make sure the reaction of the MT runs in forward direction!

        % set lb=0 for all reactions to avoid forced fluxes
        ind_fr = getAllVar(model,{'F';'R'}); 
        model.var_lb(ind_fr) = 0;

        % remove objective
        model.f = zeros(length(model.varNames),1);
        
        % find max task production
        model_aux = model;
        model_aux.f(find(ismember(model_aux.varNames, strcat('NF_',task))))=1;
        max_task = solveTFAmodelCplex(model_aux,time_limit);
        max_task = max_task.val;
    
        % ask for flux through the reaction asociated to the MT
        model.var_ub(find(ismember(model.varNames,strcat('R_',task)))) = 0;
        model.var_lb(find(ismember(model.varNames,strcat('F_',task)))) = perc_task*max_task;
        model.var_ub(find(ismember(model.varNames,strcat('F_',task)))) = ceil(max_task);

    end
    if max_task==0
        return
    end

    if strcmp(task,'atp_m')
        model_aux = model;
        model_aux.f = zeros(length(model_aux.varNames),1);
        model_aux.f(find(ismember(model_aux.varNames, 'NF_ATPS4mi')))=1;
        max_task_atps = solveTFAmodelCplex(model_aux,time_limit);
        max_task_atps = max_task_atps.val;

        model.var_lb(find(ismember(model.varNames,'F_ATPS4mi'))) = perc_task*max_task_atps;
    end

    % minimize number of reactions active
    ind_fu_bu = getAllVar(model, {'FU';'BU'});
    model.f(ind_fu_bu) = 1;
    model.objtype = 1; 

    fprintf('Metabolic Task: %s\n',task);
    %% find minimal network
    sol = solveTFAmodelCplex(model,time_limit,[],mipTolInt,emphPar,feasTol,scalPar,[]);
    
    if isempty(sol.x)
        return
    end
    
    % extract active reactions
    bfuse = sol.x(ind_fu_bu);
    rxnsBFUSE = find(bfuse > 0.5);
    
    rxnNames = model.varNames(ind_fu_bu(rxnsBFUSE));
    rxnNames = strrep(strrep(rxnNames, 'FU_', ''),'BU_', '');
    ba = ismember(rxnNames, model.rxns);
    if sum(ba) == length(ba)
        rxnFormulas = printRxnFormula(model, rxnNames, false);
        table = [rxnNames rxnFormulas];
    end
    
    % identify alternative minimal networks
    path_save_alt = [path_save, '/alternatives_',task];
    DPs = findAltMinea(model,num_alternatives,size_MiNs,ind_fu_bu,sol,path_save_alt,CplexParameters,time_limit);
    for j = 1:size(DPs,2)     
        this_dp = DPs(:,j);
        id_rxns = find(this_dp(ind_fu_bu)>0.5);
        rxnNames = model.varNames(ind_fu_bu(id_rxns));
        rxnNames = strrep(strrep(rxnNames, 'FU_', ''),'BU_', '');
        [~,id_rxns] = ismember(rxnNames,model.rxns);
        rxnFormulas = printRxnFormula(model, model.rxns(id_rxns), false);
        table = [rxnNames rxnFormulas];
        subnetworks{j,1} = table;
    end

    table_MiNs = [{task} {subnetworks}];
   save(strcat(path_save,'/MiNs/table_MiNs_',task,'.mat'),'table_MiNs')
end
