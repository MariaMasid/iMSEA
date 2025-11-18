function model_remi = build_FBA_model_remi(models,rxns_dereg,ratio_dereg,common_rxns_alt,conditions,threshold)

% models is a struct() variable with the individual models for each
% condition in fields named as defined in conditions

% create one model by combining all models for each condition
    for i = 1:length(conditions)-1
        if i == 1
            model1 = models.(['model_',conditions{i}]);
            model2 = models.(['model_',conditions{i+1}]);
            model_remi.mets = [strcat(conditions{i},'_',model1.mets);strcat(conditions{i+1},'_',model2.mets)];
            model_remi.rxns = [strcat(conditions{i},'_',model1.rxns);strcat(conditions{i+1},'_',model2.rxns)];
            model_remi.S = sparse(numel(model_remi.mets), numel(model_remi.rxns));
            model_remi.S(1:numel(model1.mets),1:numel(model1.rxns)) = model1.S;
            model_remi.S(numel(model1.mets)+1:numel(model_remi.mets),numel(model1.rxns)+1:numel(model_remi.rxns)) = model2.S;
            model_remi.ub = [model1.ub;model2.ub];
            model_remi.lb = [model1.lb;model2.lb];
            model_remi.b = [model1.b;model2.b];
            model_remi.c = [model1.c;model2.c];
            model_remi.csense = repmat('E',length(model_remi.mets),1);
            model_remi.osense = -1;
            model_remi.rev = [model1.rev;model2.rev];
          
        else
            modeli = models.(['model_',conditions{i+1}]);
            model_remi.mets = [model_remi.mets;strcat(conditions{i+1},'_',modeli.mets)];
            model_remi.rxns = [model_remi.rxns;strcat(conditions{i+1},'_',modeli.rxns)];
            model_remi.S(size(model_remi.S,1)+1:numel(model_remi.mets),size(model_remi.S,2)+1:numel(model_remi.rxns)) = modeli.S;
            model_remi.ub = [model_remi.ub;modeli.ub];
            model_remi.lb = [model_remi.lb;modeli.lb];
            model_remi.b = [model_remi.b;modeli.b];
            model_remi.c = [model_remi.c;modeli.c];
            model_remi.csense = repmat('E',length(model_remi.mets),1);
            model_remi.osense = -1;
            model_remi.rev = [model_remi.rev;modeli.rev];
     
        end

    end
    
    info.vartypes = model1.types;

    model_remi = convFBA2MILP(model_remi,info);
    model_remi = addNetFluxVariables(model_remi);
    model_remi.description = 'MILP remi model FBA';

    model_remi.matrix_test = model_remi.S;
    model_remi.b_test = model_remi.b;
    model_remi.csense_test = model_remi.csense;
    model_remi.mets_test = model_remi.mets;

    % add constraint ratios consistent with REMI solution
    sigma = 1e-5; % as used in REMI method
    basal_flux = 15e-4; % as used in REMI method
    
    data_ratios = fields(ratio_dereg);
    rxns_remi_all = {};
    ratio_rxns_remi_all = [];
    names_ratio_all={};
    for cond = 1:length(data_ratios) 

        common_rxns_remi = strrep(common_rxns_alt(find(contains(common_rxns_alt,data_ratios{cond}))),'Bi_','');
        [~,ii] = ismember(common_rxns_remi,strcat([data_ratios{cond},'_'],rxns_dereg.(data_ratios{cond})'));
        ratio_rxns_remi = ratio_dereg.(data_ratios{cond})(ii);
        rxns_remi = strrep(common_rxns_remi,[data_ratios{cond},'_'],'');

        names_ratio = strsplit(data_ratios{cond},'_vs_');
        
        for i = 1:length(rxns_remi)
    
            if ratio_rxns_remi(i)>=threshold
    
                % v_cond2/v_cond1>=ratio; v_cond2 -ratio*v_cond1 >= -sigma
                [~,ind_F_v_cond1] = ismember(strcat('F_',names_ratio{2},'_', rxns_remi{i}),model_remi.varNames);
                [~,ind_R_v_cond1] = ismember(strcat('R_',names_ratio{2},'_', rxns_remi{i}),model_remi.varNames);
                [~,ind_F_v_cond2] = ismember(strcat('F_',names_ratio{1},'_', rxns_remi{i}),model_remi.varNames);
                [~,ind_R_v_cond2] = ismember(strcat('R_',names_ratio{1},'_', rxns_remi{i}),model_remi.varNames);
                model_remi.constraintNames(end+1) = common_rxns_remi(i);
    
                model_remi.A(end+1,ind_F_v_cond2) = 1;
                model_remi.A(end,ind_R_v_cond2) = 1;
                model_remi.A(end,ind_F_v_cond1) = -ratio_rxns_remi(i);
                model_remi.A(end,ind_R_v_cond1) = -ratio_rxns_remi(i);
                model_remi.constraintType(end+1) = {'>'};
                model_remi.rhs(end+1) = -sigma;
    
                model_remi.constraintNames(end+1) = {strcat('basal_flux_',names_ratio{2},'_',rxns_remi{i})};
                model_remi.A(end+1,ind_F_v_cond1) = 1;
                model_remi.A(end,ind_R_v_cond1) = 1;
                model_remi.constraintType(end+1) = {'>'};
                model_remi.rhs(end+1) = basal_flux;
    
                model_remi.constraintNames(end+1) = {strcat('basal_flux_',names_ratio{1},'_',rxns_remi{i})};
                model_remi.A(end+1,ind_F_v_cond2) = 1;
                model_remi.A(end,ind_R_v_cond2) = 1;
                model_remi.constraintType(end+1) = {'>'};
                model_remi.rhs(end+1) = basal_flux;
    
                % store constraints to test during sampling
                [~,ind_v_cond1] = ismember(strcat(names_ratio{2},'_',rxns_remi{i}), model_remi.rxns);
                [~,ind_v_cond2] = ismember(strcat(names_ratio{1},'_',rxns_remi{i}), model_remi.rxns);
                model_remi.mets_test(end+1) = common_rxns_remi(i);
    
                model_remi.matrix_test(end+1,ind_v_cond2) = 1;
                model_remi.matrix_test(end,ind_v_cond1) = -ratio_rxns_remi(i);
                model_remi.csense_test(end+1) = 'G';
                model_remi.b_test(end+1) = -sigma;
    
                model_remi.mets_test(end+1) = {strcat('basal_flux_',names_ratio{2},'_',rxns_remi{i})};
                model_remi.matrix_test(end+1,ind_v_cond1) = 1;
                model_remi.csense_test(end+1) = 'G';
                model_remi.b_test(end+1) = basal_flux;
    
                model_remi.mets_test(end+1) = {strcat('basal_flux_',names_ratio{1},'_',rxns_remi{i})};
                model_remi.matrix_test(end+1,ind_v_cond2) = 1;
                model_remi.csense_test(end+1) = 'G';
                model_remi.b_test(end+1) = basal_flux;
    
                
            elseif ratio_rxns_remi(i)<=1/threshold
    
                % v_cond2/v_cond1<=ratio; v_cond2 - ratio*v_cond1 <= sigma
                [~,ind_F_v_cond1] = ismember(strcat('F_',names_ratio{2},'_', rxns_remi{i}),model_remi.varNames);
                [~,ind_R_v_cond1] = ismember(strcat('R_',names_ratio{2},'_', rxns_remi{i}),model_remi.varNames);
                [~,ind_F_v_cond2] = ismember(strcat('F_',names_ratio{1},'_', rxns_remi{i}),model_remi.varNames);
                [~,ind_R_v_cond2] = ismember(strcat('R_',names_ratio{1},'_', rxns_remi{i}),model_remi.varNames);
                model_remi.constraintNames(end+1) = common_rxns_remi(i);
    
                model_remi.A(end+1,ind_F_v_cond2) = 1;
                model_remi.A(end,ind_R_v_cond2) = 1;
                model_remi.A(end,ind_F_v_cond1) = -ratio_rxns_remi(i);
                model_remi.A(end,ind_R_v_cond1) = -ratio_rxns_remi(i);
                model_remi.constraintType(end+1) = {'<'};
                model_remi.rhs(end+1) = sigma;
    
                model_remi.constraintNames(end+1) = {strcat('basal_flux_',names_ratio{2},'_',rxns_remi{i})};
                model_remi.A(end+1,ind_F_v_cond1) = 1;
                model_remi.A(end,ind_R_v_cond1) = 1;
                model_remi.constraintType(end+1) = {'>'};
                model_remi.rhs(end+1) = basal_flux;
    
                model_remi.constraintNames(end+1) = {strcat('basal_flux_',names_ratio{1},'_',rxns_remi{i})};
                model_remi.A(end+1,ind_F_v_cond2) = 1;
                model_remi.A(end,ind_R_v_cond2) = 1;
                model_remi.constraintType(end+1) = {'>'};
                model_remi.rhs(end+1) = basal_flux;
    
                % store constraints to test during sampling
                [~,ind_v_cond1] = ismember(strcat(names_ratio{2},'_',rxns_remi{i}), model_remi.rxns);
                [~,ind_v_cond2] = ismember(strcat(names_ratio{1},'_',rxns_remi{i}), model_remi.rxns);
                model_remi.mets_test(end+1) = common_rxns_remi(i);
    
                model_remi.matrix_test(end+1,ind_v_cond2) = 1;
                model_remi.matrix_test(end,ind_v_cond1) = -ratio_rxns_remi(i);
                model_remi.csense_test(end+1) = 'L';
                model_remi.b_test(end+1) = sigma;
    
                model_remi.mets_test(end+1) = {strcat('basal_flux_',names_ratio{2},'_',rxns_remi{i})};
                model_remi.matrix_test(end+1,ind_v_cond1) = 1;
                model_remi.csense_test(end+1) = 'G';
                model_remi.b_test(end+1) = basal_flux;
    
                model_remi.mets_test(end+1) = {strcat('basal_flux_',names_ratio{1},'_',rxns_remi{i})};
                model_remi.matrix_test(end+1,ind_v_cond2) = 1;
                model_remi.csense_test(end+1) = 'G';
                model_remi.b_test(end+1) = basal_flux;
    
            end
        end
        rxns_remi_all = [rxns_remi_all;rxns_remi];
        ratio_rxns_remi_all = [ratio_rxns_remi_all;ratio_rxns_remi];
        names_ratio_all = [names_ratio_all;repmat(names_ratio,length(rxns_remi),1)];
    end


    sol = solveTFAmodelCplex(model_remi,60);
    [~,ind_F_v_cond1] = ismember(strcat('F_',names_ratio_all(:,2),'_', rxns_remi_all),model_remi.varNames);
    [~,ind_R_v_cond1] = ismember(strcat('R_',names_ratio_all(:,2),'_', rxns_remi_all),model_remi.varNames);
    [~,ind_F_v_cond2] = ismember(strcat('F_',names_ratio_all(:,1),'_', rxns_remi_all),model_remi.varNames);
    [~,ind_R_v_cond2] = ismember(strcat('R_',names_ratio_all(:,1),'_', rxns_remi_all),model_remi.varNames);
    [ratio_rxns_remi_all  (sol.x(ind_F_v_cond2)+sol.x(ind_R_v_cond2))./(sol.x(ind_F_v_cond1)+sol.x(ind_R_v_cond1))]

end