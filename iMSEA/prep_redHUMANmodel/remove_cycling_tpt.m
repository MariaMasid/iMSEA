function model = remove_cycling_tpt(model)
   
% function to remove transport reactions that cycle and are not connected
% to core metabolites.
    load('./data/cofactors_list.mat')
    model.isDrain = zeros(size(model.rxns));
    drains = extract_drains(model);
    model.isDrain(find(ismember(model.rxns,drains)))=1;

    particip_mets = sum(logical(model.S),2);
    particip_mets_tpt = sum(logical(model.S(:,find(model.isTrans))),2);
    particip_mets_drains = sum(logical(model.S(:,find(model.isDrain))),2);
    particip_mets_non_tpt = sum(logical(model.S(:,find(~model.isTrans))),2);
    particip_mets_non_tpt_drains = sum(logical(model.S(:,find(~model.isTrans & ~model.isDrain))),2);

    cycling_tpt_mets = find(particip_mets_tpt & ~particip_mets_non_tpt);
    cycling_tpt_mets = model.mets(cycling_tpt_mets);

    core_mets = model.mets(find(particip_mets_non_tpt_drains));
    core_mets_no_cofactors = setdiff(core_mets,cofactors_list);


    for i = 1:length(cycling_tpt_mets)
        rxns_this_met = model.rxns(find(model.S(find(ismember(model.mets,cycling_tpt_mets(i))),:)));
        ss_this_met = model.subSystems(find(model.S(find(ismember(model.mets,cycling_tpt_mets(i))),:)));
        cycling_tpt_mets(i,2) = {[rxns_this_met printRxnFormula(model,rxns_this_met) ss_this_met]};
        mets_rxns_this_met={};
        for j=1:length(rxns_this_met)
            mets_rxns_this_met = unique([mets_rxns_this_met;model.mets(find(model.S(:,find(ismember(model.rxns,rxns_this_met(j))))))]);
        end
        cycling_tpt_mets(i,3) = {mets_rxns_this_met};   
        cycling_tpt_mets(i,4) = {any(ismember(mets_rxns_this_met,core_mets_no_cofactors))};
    end

    core_mets_no_cofactors_no_comp = cellfun(@(x) x(1:end-2), core_mets_no_cofactors, 'UniformOutput', false);
    cycling_mets_no_comp = cellfun(@(x) x(1:end-2), cycling_tpt_mets(:,1), 'UniformOutput', false);
    
    rxns_to_rmv = {};
    aa={};
    for i = 1:length(cycling_tpt_mets)
        % if the tpt reaction does not have core metabolites (from any compartment), nor is transporting only cofactors
        if ~cycling_tpt_mets{i,4} && ~ismember(cycling_tpt_mets{i},cofactors_list) && ~ismember(cycling_mets_no_comp{i},core_mets_no_cofactors_no_comp)
            rxns_to_rmv = unique([rxns_to_rmv;cycling_tpt_mets{i,2}(:,1)]);
            aa = [aa;cycling_tpt_mets(i)];
        end
    end


    %block reactions and run minmax to remove other blocked reactions from
    %the network too.
    [~,ii] = ismember(rxns_to_rmv,model.rxns);
    model.lb(ii) = 0;
    model.ub(ii) = 0;
    minmax = runMinMax(model,model.rxns);

    rxns_to_rmv2 = model.rxns(find(abs(minmax(:,1))<1e-6 & abs(minmax(:,2))<1e-6));

    % remove rxns from model
    model = removeRxns(model,rxns_to_rmv2);

end







