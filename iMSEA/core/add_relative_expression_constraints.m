function model = add_relative_expression_constraints(model,conditions,dereg_rxns_all,dereg_ratio_all)

% formulation:
% (F+R)_2/(F+R)_1 > alpha - 1/(F+R)*sigma
% (F+R)_2/(F+R)_1 < beta + 1/(F+R)*sigma

% Maria Masid 2024


    %% parameters 
    bigM       = 1000;
    epsilon    = 1e-5;
    basal_flux = 15e-4; %0.0001; % needs to be bigger than epsilon

    % create one model by combining all models for each condition
    for i = 1:length(conditions)-1
        if i == 1
            model_all.var_ub = [model.var_ub;model.var_ub];
            model_all.var_lb = [model.var_lb;model.var_lb];
            model_all.varNames =[strcat(conditions{i},'_',model.varNames);strcat(conditions{i+1},'_',model.varNames)];
            model_all.vartypes = [model.vartypes;model.vartypes];
            model_all.constraintNames=[strcat(conditions{i},'_',model.constraintNames);strcat(conditions{i+1},'_',model.constraintNames)];
            model_all.constraintType=[model.constraintType;model.constraintType];
            model_all.A=sparse(numel(model_all.constraintNames), numel(model_all.varNames));
            model_all.A(1:numel(model.constraintNames),1:numel(model.varNames)) = model.A;
            model_all.A(numel(model.constraintNames)+1:numel(model_all.constraintNames),numel(model.varNames)+1:numel(model_all.varNames))=model.A;
            model_all.rhs=[model.rhs;model.rhs];
        else
            model_all.var_ub = [model_all.var_ub;model.var_ub];
            model_all.var_lb = [model_all.var_lb;model.var_lb];
            model_all.varNames =[model_all.varNames;strcat(conditions{i+1},'_',model.varNames)];
            model_all.vartypes = [model_all.vartypes;model.vartypes];
            model_all.constraintNames=[model_all.constraintNames;strcat(conditions{i+1},'_',model.constraintNames)];
            model_all.constraintType=[model_all.constraintType;model.constraintType];
            model_all.A(size(model_all.A,1)+1:numel(model_all.constraintNames),size(model_all.A,2)+1:numel(model_all.varNames))=model.A;
            model_all.rhs=[model_all.rhs;model.rhs];
        end

    end
    model = model_all;

    % CONSTRAINTS:
    data_ratios = fields(dereg_ratio_all);
    for cond = 1:length(data_ratios)
        dereg_ratio = dereg_ratio_all.(data_ratios{cond});
        dereg_rxns = dereg_rxns_all.(data_ratios{cond});
    
        names_ratio = strsplit(data_ratios{cond},'_vs_');
    
        for i = 1:length(dereg_rxns)
            [~,ind_F] = ismember(strcat(names_ratio{2},'_F_', dereg_rxns{i}),model.varNames);
            [~,ind_R] = ismember(strcat(names_ratio{2},'_R_', dereg_rxns{i}),model.varNames);
            [~,ind_PF] = ismember(strcat(names_ratio{1},'_F_', dereg_rxns{i}),model.varNames);
            [~,ind_PR] = ismember(strcat(names_ratio{1},'_R_', dereg_rxns{i}),model.varNames);
            
            if dereg_ratio(i)>1
                % (F2+R2) > (F1+R1)*ratio - sigma
                % (F2+R2) - (F1+R1)*ratio + sigma > 0
                % F2 + R2 - F1*ratio - R1*ratio + sigma > 0
                
                % 1. add new variable : sigma
                [num_constr,num_vars] = size(model.A);
                model.varNames{num_vars+1,1} = strcat('sigma_',data_ratios{cond},'_',dereg_rxns{i});
                model.var_lb(num_vars+1,1)   = 0;
                model.var_ub(num_vars+1,1)   = bigM;
                model.vartypes{num_vars+1,1} = 'C';
                model.A(num_constr,num_vars+1) = 0;
                
                % 2. add constraint
                [num_constr,~] = size(model.A);
                model.constraintNames{num_constr+1,1} = strcat('iMSEA_rel_constr_',data_ratios{cond},'_',dereg_rxns{i});
                model.constraintType{num_constr+1,1}  = '>'; 
                model.rhs(num_constr+1) = 0; 
                model.A(num_constr+1,[ind_PF ind_PR ind_F ind_R num_vars+1]) = [1 1 -dereg_ratio(i) -dereg_ratio(i) 1];
                
               
            else
                % (F2+R2) < (F1+R1)*ratio + sigma
                % (F2+R2) - (F1+R1)*ratio - sigma < 0
                % F2 + R2 - F1*ratio - R1*ratio - sigma < 0
                
                % 1. add new variable : sigma
                [num_constr,num_vars] = size(model.A);
                model.varNames{num_vars+1,1} = strcat('sigma_',data_ratios{cond},'_',dereg_rxns{i});
                model.var_lb(num_vars+1,1)   = 0;
                model.var_ub(num_vars+1,1)   = bigM;
                model.vartypes{num_vars+1,1} = 'C';
                model.A(num_constr,num_vars+1) = 0;
                
                % 2. add constraint
                [num_constr,~] = size(model.A);
                model.constraintNames{num_constr+1,1} = strcat('iMSEA_rel_constr_',data_ratios{cond},'_',dereg_rxns{i});
                model.constraintType{num_constr+1,1}  = '<'; 
                model.rhs(num_constr+1) = 0; 
                model.A(num_constr+1,[ind_PF ind_PR ind_F ind_R num_vars+1]) = [1 1 -dereg_ratio(i) -dereg_ratio(i) -1];
                
            end
        
             % 3. add new binary variable and constrain to control flux if constrain is active
            [num_constr,num_vars] = size(model.A);
            model.varNames{num_vars+1,1} = strcat('Bi_',data_ratios{cond},'_',dereg_rxns{i});
            model.var_lb(num_vars+1,1)   = 0;
            model.var_ub(num_vars+1,1)   = 1;
            model.vartypes{num_vars+1,1} = 'B';
            model.A(num_constr,num_vars+1) = 0;
    
            % (F2 + R2) > Bi*basal_flux
            % (F2 + R2) - Bi*basal_flux >0
            [num_constr,~] = size(model.A);
            model.constraintNames{num_constr+1,1} = strcat('iMSEA_B_constr_',names_ratio{1},'_',dereg_rxns{i});
            model.constraintType{num_constr+1,1}  = '>'; 
            model.rhs(num_constr+1) = 0; 
            model.A(num_constr+1,[ind_PF ind_PR num_vars+1]) = [1 1 -basal_flux];
    
            % (F1 + R1) > Bi*basal_flux
            [num_constr,~] = size(model.A);
            model.constraintNames{num_constr+1,1} = strcat('iMSEA_B_constr_',names_ratio{2},'_',dereg_rxns{i});
            model.constraintType{num_constr+1,1}  = '>'; 
            model.rhs(num_constr+1) = 0; 
            model.A(num_constr+1,[ind_F ind_R num_vars+1]) = [1 1 -basal_flux];
    
            % 4. add constraint bounds sigma
            % epsilon(1-Bi) < sigma 
            % -Bi*epsilon - sigma < -epsilon
            ind_sigma = find(ismember(model.varNames,strcat('sigma_',data_ratios{cond},'_',dereg_rxns{i})));
            ind_Bi = find(ismember(model.varNames,strcat('Bi_',data_ratios{cond},'_',dereg_rxns{i}))); 
            [num_constr,~] = size(model.A);
            model.constraintNames{num_constr+1,1} = strcat('iMSEA_sigma_constr_',data_ratios{cond},'_',dereg_rxns{i});
            model.constraintType{num_constr+1,1}  = '<'; 
            model.rhs(num_constr+1) = -epsilon; 
            model.A(num_constr+1,[ind_Bi ind_sigma]) = [-epsilon -1];
    
            % sigma < epsilon + (1-Bi)*M 
            % sigma+Bi*M < epsilon + M
            ind_sigma = find(ismember(model.varNames,strcat('sigma_',data_ratios{cond},'_',dereg_rxns{i})));
            ind_Bi = find(ismember(model.varNames,strcat('Bi_',data_ratios{cond},'_',dereg_rxns{i}))); 
            [num_constr,~] = size(model.A);
            model.constraintNames{num_constr+1,1} = strcat('iMSEA_sigma_constr_',data_ratios{cond},'_',dereg_rxns{i});
            model.constraintType{num_constr+1,1}  = '<'; 
            model.rhs(num_constr+1) = epsilon + bigM; 
            model.A(num_constr+1,[ind_sigma ind_Bi]) = [1 bigM];
        end  
    end  
    
    % add new variable sum of Bi
    [num_constr,num_vars] = size(model.A);
    total_dereg_rxns = sum(cellfun(@(x) numel(dereg_rxns_all.(x)), fieldnames(dereg_rxns_all)));
    model.varNames{num_vars+1,1} = 'iMSEA_SUM_Bvars';
    model.var_lb(num_vars+1,1)   = 0;
    model.var_ub(num_vars+1,1)   = total_dereg_rxns+1;
    model.vartypes{num_vars+1,1} = 'I';
    model.A(num_constr,num_vars+1) = 0;

    ind_all_Bi = find(contains(model.varNames,'Bi_'));
    [num_constr,~] = size(model.A);
    model.constraintNames{num_constr+1,1} = strcat('iMSEA_SUM_constr');
    model.constraintType{num_constr+1,1}  = '='; 
    model.rhs(num_constr+1) = 0; 
    model.A(num_constr+1,[ind_all_Bi' num_vars+1]) = [-ones(1,length(ind_all_Bi)) 1];
 
    % set the sum_Bi as objective for the solver
    model.f = zeros(length(model.varNames),1);
    model.f(end) = 1;   
    model.objtype = -1;
    
end
    