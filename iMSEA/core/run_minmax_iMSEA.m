function minmax = run_minmax_iMSEA(model,tGEX_model,max_obj,common_rxns_alt,rxns_dereg,ratio_dereg,parameters,Tminmax)

if nargin<8
    Tminmax=1;
end

    % constrain models according to the physiology
    for i = 1:length(parameters.conditions)    
        models.(['model_' parameters.conditions{i}]) = model;   
        models.(['model_' parameters.conditions{i}]).lb(find(ismember(model.rxns, 'biomass'))) = max_obj(i, 1);
        models.(['model_' parameters.conditions{i}]).ub(find(ismember(model.rxns, 'biomass'))) = max_obj(i, 2);
        
        if contains(parameters.project, 'BRCA1_ovarian_cancer')
            models.(['model_' parameters.conditions{i}]).lb(find(ismember(model.rxns, 'ATPM'))) = 1.07; % for cancer case obtained from ...
        end
    end
        
    % build the REMI FBA-MILP model
    model_remi = build_FBA_model_remi(models,rxns_dereg,ratio_dereg,common_rxns_alt,parameters.conditions,parameters.threshold);

    
    % perform minmax in the REMI FBA-MILP model
    ind_nf = getAllVar(model_remi,{'NF'});
    minmax_NF = runTMinMax(model_remi,model_remi.varNames(ind_nf),parameters.time_limit);

    minmax = struct();
    for i = 1:length(parameters.conditions)
        ind_cond = find(contains(model_remi.varNames(ind_nf), parameters.conditions{i}));
        minmax.(['minmax_',parameters.conditions{i}]) = minmax_NF(ind_cond, :);
    end

    save(['./output/',parameters.project,'/WS4_minmax_remiFBA'])

    if Tminmax
        % test feasibility of the minmax bounds in the REMI TFA model
        tGEX_model.f = zeros(size(tGEX_model.varNames));
        tGEX_vars = model_remi.varNames(ind_nf);
        for i = 1:numel(parameters.conditions)
            tGEX_vars = strrep(tGEX_vars, strcat('NF_', parameters.conditions{i}), strcat(parameters.conditions{i}, '_NF'));
        end
    
        minmax_NF_thermo = minmax_NF;
        thermo_feasibility = nan(length(tGEX_vars),2);
        for i = 1:length(tGEX_vars)
            disp([num2cell(i) tGEX_vars(i)])
            ind_this_var = find(ismember(tGEX_model.varNames,tGEX_vars(i)));
            aux_model = tGEX_model;
            for j = 1:2
                aux_model.var_lb(ind_this_var) = minmax_NF(i,j);
                aux_model.var_ub(ind_this_var) = minmax_NF(i,j);
                sol=solveTFAmodelCplex(aux_model,parameters.time_limit);
                if ~isempty(sol.x)
                    thermo_feasibility(i,j)=1;
                else
                    thermo_feasibility(i,j)=0;
                end    
            end
            if any(thermo_feasibility(i,:)==0)
                % replace thermo infeasible minmax with thermofeasible minmax
                minmax_aux = runTMinMax(tGEX_model,tGEX_vars(i),parameters.time_limit);
                minmax_NF_thermo(i,:) = minmax_aux;
            end
        end
        
        minmax = struct();
        for i = 1:length(parameters.conditions)
            ind_cond = find(contains(model_remi.varNames(ind_nf), parameters.conditions{i}));
            minmax.(['minmax_',parameters.conditions{i}]) = minmax_NF_thermo(ind_cond, :);
        end
    
        save(['./output/',parameters.project,'/WS4_minmax_remiTFA'])
    end
end
