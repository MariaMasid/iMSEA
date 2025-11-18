function [common_rxns_alt,ii_common_rxns] = find_consistent_data_rxns(model,time_limit)

model_orig = model;
% solve 1st time
sol_1 = solveTFAmodelCplex(model,time_limit);

if ~isempty(sol_1.val)
    % solve 2nd alternative
    num_consist_rxns = round(sol_1.val);
    idx_binary = find(contains(model.varNames,'Bi_'));
    idx_active = idx_binary(find(sol_1.x(idx_binary)>0.5));
    
    % constrain the maximum objective
    model.A(end+1,:) = zeros(1,size(model.A,2));
    model.A(end,idx_binary) = 1;
    model.constraintNames(end+1) = {'sum_binary_consistent'};
    model.constraintType(end+1) = {'>'};
    model.rhs(end+1) = num_consist_rxns-0.5;
        
    model.A(end+1,:) = zeros(1,size(model.A,2));
    model.A(end,idx_active) = 1;
    model.constraintNames(end+1) = {'sum_binary_active'};
    model.constraintType(end+1) = {'<'};
    model.rhs(end+1) = length(idx_active)-0.5;
    sol_2 = solveTFAmodelCplex(model,time_limit);
    
    if ~isempty(sol_2.x)
        % find intersection
        ii_common_rxns = idx_binary(find(sol_1.x(idx_binary)+sol_2.x(idx_binary)>1.5));
    
    
        % iterate
        sol_i = sol_2;
        while ~isempty(sol_i.x)
            model = model_orig;
            % constrain the maximum objective
            model.A(end+1,:) = zeros(1,size(model.A,2));
            model.A(end,idx_binary) = 1;
            model.constraintNames(end+1) = {'sum_binary_consistent'};
            model.constraintType(end+1) = {'>'};
            model.rhs(end+1) = num_consist_rxns-0.5;
    
            model.A(end+1,:) = zeros(1,size(model.A,2));
            model.A(end,ii_common_rxns) = 1;
            model.constraintNames(end+1) = {'sum_binary_active'};
            model.constraintType(end+1) = {'<'};
            model.rhs(end+1) = length(ii_common_rxns)-1;
    
            sol_i = solveTFAmodelCplex(model,time_limit);
            if ~isempty(sol_i.x)
                idx_active = idx_binary(find(sol_i.x(idx_binary)>0.5));
                ii_common_rxns = intersect(ii_common_rxns,idx_active);
                length(ii_common_rxns)
            end
        end
    
        % find the common reactions
        common_rxns_alt = model.varNames(ii_common_rxns);
    else
        ii_common_rxns = idx_active;
        common_rxns_alt = model.varNames(idx_active);
    end
else
    error('Ratios for this p-value cannot be integrated. Redefine the p-values threshold')
end