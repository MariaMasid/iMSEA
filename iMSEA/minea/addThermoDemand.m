function model = addThermoDemand(model,bbbs,thermo_data,bounds,add_thermo)
%function to add a demand reaction for a BBB
%
% INPUTS: - model: tfa model
%         - bbbs:  
%  
% OUTPUTS: - model: model with the demand reaction added

if nargin<4 || isempty(bounds)
    bounds = [zeros(size(bbbs)) 100*ones(size(bbbs))];
end

if nargin<5
    add_thermo=1;
end
ind_vars = getAllVar(model,{'F';'R';'LC'});

% we keep the bounds of the variables
bounds_vars = [model.varNames(ind_vars)...
               num2cell([model.var_lb(ind_vars) model.var_ub(ind_vars)])];

for i = 1:size(bbbs,1)           
    rxn_name = strcat('DM_',bbbs{i});
    stoich = -1;
    rev_flag    = true;
    lb = bounds(i,1);
    ub = bounds(i,2);
    obj_coeff   = 0;
    subsystem  = 'Demand';
    [model, DM_rxn_exists ] = addReaction(model, rxn_name, bbbs(i), stoich, rev_flag, lb, ub, obj_coeff, subsystem);
    if ~isempty(DM_rxn_exists)
        model.rxns{DM_rxn_exists} = rxn_name;
        model.lb(DM_rxn_exists) = bounds(i,1);
        model.ub(DM_rxn_exists) = bounds(i,2);
    else
        model.rxnMapResult{end+1} = 'drain flux';
        model.isTrans(end+1) = 0; 
        model.grRules{end+1} = '';
        model.rules{end+1} = '';
        model.rxnGeneMat(end+1,:) = 0;
    end
end

if add_thermo
    model = TFAprepconv(model,thermo_data);
else
    model = convFBA2MILP(model,thermo_data);
    model = addNetFluxVariables(model);
end

[~,ii] = ismember(bounds_vars(:,1),model.varNames);
model.var_lb(ii(find(ii))) = cell2mat(bounds_vars(find(ii),2));
model.var_ub(ii(find(ii))) = cell2mat(bounds_vars(find(ii),3));



