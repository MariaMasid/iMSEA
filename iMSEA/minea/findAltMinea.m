function sol_matrix = findAltMinea(model,numsol,size_mins,ind_fu_bu,sol,path_save,CplexParameters,time_limit)

    % Set properly the desired parameters for cplex LP and MILP
    [mipTolInt, scalPar, feasTol, emphPar] = setCplexParamHelper(CplexParameters);

   max_size_min = sol.val+size_mins;
   store_obj = sol.val;
   z_matrix = sol.x(ind_fu_bu);
   sol_matrix = sol.x;
   [num_cons,num_vars] = size(model.A);
   
   % add constraints SUM_BFUSE 
   mat = zeros(1,num_vars);
   mat(ind_fu_bu) = 1;
   model.A = [model.A;mat];
   model.constraintNames(end+1) = {'SUM_BFUSE'};
   model.constraintType((end+1)) = {'>'};
   model.rhs(end+1) = floor(sol.val/2);
   
   
   mat = zeros(1,num_vars);
   mat(ind_fu_bu) = 1;
   model.A = [model.A;mat];
   model.constraintNames(end+1) = {'SUM_BFUSE'};
   model.constraintType((end+1)) = {'<'};
   model.rhs(end+1) = ceil(2*sol.val);
   
   
   % find alternative solutions
   for i = 1:numsol
       fprintf('Number of DPs:\t%d\n',i);
       mat = zeros(1,num_vars);
       ind_active_rxns = find(sol.x(ind_fu_bu)>0.5);
       % new constraint: 1*activeUseVar1 + 1*activeUseVar2 + 1*activeUseVar3 + ... < size_min - 0.5
       mat(ind_fu_bu(ind_active_rxns)) = 1;
       model.A = [model.A;mat];
       model.constraintNames{end+1} = ['integercut' num2str(i)];
       model.constraintType((end+1)) = {'<'};
       model.rhs(end+1) = length(ind_active_rxns)-0.5;
       
       sol = solveTFAmodelCplex(model,time_limit,[],mipTolInt,emphPar,feasTol,scalPar, []);
       
       if isempty(sol.x) || length(find(sol.x(ind_fu_bu)>0.5)) > max_size_min
           break
       end

       z_matrix = [z_matrix sol.x(ind_fu_bu)];
       store_obj(end+1) = sol.val;
       sol_matrix = [sol_matrix sol.x];
       if mod(i,10)==0
           save(path_save,'z_matrix','store_obj','sol_matrix','model');
       end

   end
   save(path_save,'z_matrix','store_obj','sol_matrix','model');
   
end