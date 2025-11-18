function model_sample = constrain_model_to_subspace(model,bdrs_remi,d,obj_type)

    model_sample = model;

    [~,ind_rxn] = ismember(strcat('NF_',bdrs_remi(d)),model.varNames);
    [~,ind_bdrs_remi] = ismember(strcat('NF_',bdrs_remi),model.varNames);
    
    % set rxn as objective
    model.f = zeros(size(model.f));
    model.f(ind_rxn) = 1;

    % optimize for objective type (min = 1, max = -1)
    model.objtype = obj_type;
    sol = solveTFAmodelCplex(model,600);

    %  define subspace for bdrs w/ remi constraints
    model_sample.var_lb(ind_bdrs_remi(find(sol.x(ind_bdrs_remi)>1e-6))) = 15e-4;
    model_sample.var_ub(ind_bdrs_remi(find(sol.x(ind_bdrs_remi)<-1e-6))) = -15e-4;
    
    model_rxns_f = strrep(model_sample.varNames(ind_bdrs_remi(find(sol.x(ind_bdrs_remi)>1e-6))),'NF_','');
    model_sample.lb(find(ismember(model_sample.rxns,model_rxns_f))) = 15e-4;

    model_rxns_r = strrep(model_sample.varNames(ind_bdrs_remi(find(sol.x(ind_bdrs_remi)<-1e-6))),'NF_','');
    model_sample.ub(find(ismember(model_sample.rxns,model_rxns_r))) = -15e-4;

   
%     ind_nf = getAllVar(model,{'NF'});
%     minmax = runTMinMax(model, model.varNames(ind_nf));
%     
%     % set minmax as lb and ub in FBA model
%     model_sample.lb = minmax(:,1);
%     model_sample.ub = minmax(:,2);
%     
%     % set minmax as lb and ub in MILP-FBA-REMI model
%     model_sample.var_lb(ind_nf) = minmax(:,1);
%     model_sample.var_ub(ind_nf) = minmax(:,2);

end