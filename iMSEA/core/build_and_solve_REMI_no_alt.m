function [tGEX,common_rxns_alt] = build_and_solve_REMI_no_alt(model,conditions,rxns_dereg,ratio_dereg,rxns_to_fix,...
                                  d_time,path_to_save_alt,time_limit,num_alt,output_filename,project)

tGEX = add_relative_expression_constraints(model,conditions,rxns_dereg,ratio_dereg);
tGEX.description='iMSEA model with relative expression data';

for i= 1:length(conditions)
    tGEX.var_ub(find(ismember(tGEX.varNames,strcat(conditions{i},'_F_biomass')))) = log(2)/d_time.ub(i);
    tGEX.var_lb(find(ismember(tGEX.varNames,strcat(conditions{i},'_F_biomass')))) = log(2)/d_time.lb(i);
end

if ~isempty(rxns_to_fix)
    [~,ii] = ismember(rxns_to_fix,tGEX.varNames);
    tGEX.var_lb(ii) = 1;
    [~,ii] = ismember(strrep(rxns_to_fix,'Bi_','sigma_'),tGEX.varNames);
    tGEX.var_ub(ii(find(ii))) = 1e-5;
end

% sol_tGEX_cancer = solveTFAmodelCplex(tGEX,60);
% ind_B = find(contains(tGEX.varNames,'Bi_'));
% findAltCombi(10,tGEX,ind_B,sol_tGEX_cancer,'./test_alternatives.mat',60);
[common_rxns_alt,ii_common_rxns] = find_consistent_data_rxns(tGEX,2*time_limit);

% fix the lower bound of the corresponding binary variables
tGEX.var_lb(ii_common_rxns) = 1;

% fix also Yplus variables to the minimum value imposed in REMI
Bi_vars = tGEX.varNames(ii_common_rxns);
kk = find(ismember(tGEX.varNames,strrep(Bi_vars,'Bi_','sigma_')));
tGEX.var_ub(kk) = 1e-5;

save(['./output/',project,'/',output_filename,'.mat'])