function sol_matrix = findAltMinea(model,numsol,size_mins,active_use_vectors,sol,path_save,CplexParameters,time_limit)

    % Set properly the desired parameters for cplex LP and MILP
    [mipTolInt, scalPar, feasTol, emphPar] = setCplexParamHelper(CplexParameters);

   % numsol: number of solutions
   % model: in TFA format
   % index_updown: indexes of varaiables for which we need alternate
   % combinations
   % path save='loaction of file in which u want to save results'
   % output save: it saves solution as well as model and Z_matrix combinations
   
   z_matrix = [];
   sol_matrix = [];
   store_obj = [];
%    sol=solveTFAmodelCplex(model,time_limit);

   obj = sol.val;
   store_obj(end+1) = obj;
   z_matrix = [z_matrix sol.x(active_use_vectors)];
   sol_matrix = [sol_matrix sol.x];
   [num_cons,num_vars] = size(model.A);
   
   % add constraint SUM_BFUSE 
   mat = zeros(1,num_vars);
   mat(active_use_vectors) = 1;
   model.A = [model.A;mat];
   model.constraintNames(end+1) = {'SUM_BFUSE'};
   model.constraintType((end+1)) = {'>'};
   model.rhs(end+1) = 10;%floor(obj/10)*10-10;
   
   
   % find alternate solutions
   for i = 1:numsol
       fprintf('Number of DPs:\t%d\n',i);
       mat = zeros(1,num_vars);
       zero_ind = find(sol.x(active_use_vectors)<0.1);
       % new constraint: 1*activeUseVar1 + 1*activeUseVar2 + 1*activeUseVar3 + ... > 0.5
       mat(active_use_vectors(zero_ind)) = 1;
       model.A = [model.A;mat];
       model.constraintNames{end+1} = ['integercut' num2str(i)];
       model.constraintType((end+1)) = {'>'};
       model.rhs(end+1) = 0.5;
       
       sol = solveTFAmodelCplex(model,time_limit,[],mipTolInt,emphPar,feasTol,scalPar, []);
       
       if isempty(sol.x)
            sol = solveTFAmodelCplex(model,2*time_limit,[],mipTolInt,emphPar,feasTol,scalPar, []);
       end   
       
       if isempty(sol.x) 
           break
       elseif sol.val < obj-size_mins
           aux = model;
           aux.var_lb(active_use_vectors(find(sol.x(active_use_vectors)>0.5))) = 1;
           sol_aux = solveTFAmodelCplex(aux,60);
           if sol_aux.val > obj-0.5
               z_matrix = [z_matrix sol_aux.x(active_use_vectors)];
               store_obj(end+1) = sol_aux.val;
               sol_matrix = [sol_matrix sol_aux.x];
               save(path_save,'z_matrix','store_obj','sol_matrix','model');
           else
               sol = solveTFAmodelCplex(model,2*time_limit,[],mipTolInt,emphPar,feasTol,scalPar, []);
               
               if isempty(sol.x)
                    break
                    
               elseif sol.val < obj-size_mins
                   aux = model;
                   aux.var_lb(active_use_vectors(find(sol.x(active_use_vectors)>0.5))) = 1;
                   sol_aux = solveTFAmodelCplex(aux,60);
                   if sol_aux.val > obj-0.5
                       z_matrix = [z_matrix sol_aux.x(active_use_vectors)];
                       store_obj(end+1) = sol_aux.val;
                       sol_matrix = [sol_matrix sol_aux.x];
                       save(path_save,'z_matrix','store_obj','sol_matrix','model');
                   else
                       break
                   end
               else
                   z_matrix = [z_matrix sol.x(active_use_vectors)];
                   store_obj(end+1) = sol.val;
                   sol_matrix = [sol_matrix sol.x];
                   save(path_save,'z_matrix','store_obj','sol_matrix','model');  
               end
           end
               
       else
           z_matrix = [z_matrix sol.x(active_use_vectors)];
           store_obj(end+1) = sol.val;
           sol_matrix = [sol_matrix sol.x];
           save(path_save,'z_matrix','store_obj','sol_matrix','model');
       end
   end
   save(path_save,'z_matrix','store_obj','sol_matrix','model');
   
end