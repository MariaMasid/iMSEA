function [warmupPts,minmax] = createHRWarmup_iMSEA(model,nPoints,Nv_tol,verbFlag,nPointsCheck)
% createHRWarmup Create a warmup point set for hit-and-run sampling by
% combining orthogonal and random points
%
% warmupPts= createHRWarmup(model,nPoints,verbFlag)
%
%INPUTS
% model     Model structure
%
%OPTIONAL INPUTS
% nPoints   Number of warmup points (Default = 5000);
% verbFlag  Verbose flag (Default = false)
%
%OUTPUT
% warmupPts Set of warmup points
%
% .. Authors:
%       - Markus Herrgard 4/21/06
%       - Richard Que 11/23/09 integrated subfunctions into script
%       - Alex Kiparissides
%       - Maria Masid 20/03/24 generate WPs for MILP (model in TFA format)

if (nargin < 2)||isempty(nPoints), nPoints = 5000; end
if (nargin < 3)||isempty(Nv_tol), Nv_tol = 1e-8; end
if (nargin < 4)||isempty(verbFlag), verbFlag = false; end
if (nargin < 5)||isempty(nPointsCheck), nPointsCheck = true; end

if isfield(model,'S')
    [nMets,nRxns] = size(model.S);
%     model.A = model.S;
end
if isfield(model,'A')
    [nCons,nVars] = size(model.A);
    ind_nf = getAllVar(model,{'NF'});
end

% if ~isfield(model,'csense')
%     model.csense(1:size(model.S,1)) = 'E';
% end

if nPointsCheck && (nPoints < nRxns*2) 
    warning(['Need a minimum of ' num2str(nRxns*2) ' warmup points']);
    nPoints = nRxns*2;
end

warmupPts = zeros(nRxns,nPoints);
minmax = zeros(nRxns,2);

i = 1;
i_store = 0;
% h = waitbar(0,'Creating warmup points ...');
%Generate the points
while i_store < nPoints
%     if mod(i,10) == 0
%         waitbar(i_store/nPoints,h);
%     end
    
    % Create random objective function
    model.f = [zeros(length(model.varNames)-nRxns,1);rand(nRxns,1)-0.5];

    for maxMin = [1, -1]
        % Set the objective function
        if i <= nRxns
            model.f = zeros(nVars,1);
            model.f(end-nRxns+i) = 1;
        end
        model.objtype = maxMin;
        
        % Determine the max or min for the rxn
        sol = solveTFAmodelCplex(model,600);
        x = sol.x;
        status = sol.cplexSolStatus;
        if isempty(status)
            sol = solveTFAmodelCplex(model,1200);
            x = sol.x;
            status = sol.cplexSolStatus;
        end

        if status == 101 || status == 102 || status == 104 || status == 105 || status == 107
            validFlag = true;
        else
            disp ('invalid solution')
            validFlag = false;
            display(status)
            pause;
        end
        
        
        % Store minmax:
        if i <= nRxns && maxMin == 1 
            minmax(i,1) = sol.x(end-nRxns+i);
        elseif i <= nRxns && maxMin == -1
            minmax(i,2) = sol.x(end-nRxns+i);
        end

        % Continue if optimal solution is found
        
        % Move points to within bounds
        x(x > model.var_ub) = model.var_ub(x > model.var_ub);
        x(x < model.var_lb) = model.var_lb(x < model.var_lb);
        
        ind_eq = find(ismember(model.constraintType,'='));
        deviation_wmpPts = max(abs(model.A(ind_eq,:)*x-model.rhs(ind_eq)));
        

        % Store point only if N*v Tolerance is satisfied
        if (maxMin == 1) 
            if (deviation_wmpPts < Nv_tol) && validFlag      
                i_store = i_store+1;
%                 fprintf('%d\n',i_store);
                warmupPts(:,i_store) = x(ind_nf);
            else
                disp ('N*v Tolerance not satisfied')
%                 fprintf('%f\n',i_store/i/2);
            end    
        else
            if (deviation_wmpPts < Nv_tol) && validFlag && i_store < nPoints   
                i_store = i_store+1;
%                 fprintf('%d\n',i_store);
                warmupPts(:,i_store) = x(ind_nf);           
            else
%                 disp ('N*v Tolerance not satisfied')
%                 fprintf('%f\n',i_store/i/2);
            end
        end
        
%         if (verbFlag)
%             if mod(i,100)==0
%                 fprintf('%4.1f\n',i_store/nPoints*100);
%             end
%         end
        
        
    end

%     if (mod(i_store,2000)==0)
%         save('warmup_points_test_subspces','warmupPts','-v7.3');
%     end

    if validFlag
        i = i+1;
    end 
end

centerPoint = mean(warmupPts,2);

% Move points in 
warmupPts = warmupPts*.33 + .67*centerPoint*ones(1,nPoints);

% close(h);
