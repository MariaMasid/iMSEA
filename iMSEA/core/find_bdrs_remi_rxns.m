function bdrs_remi = find_bdrs_remi_rxns_multi(models,common_rxns_alt,minmax,ratios)

    common_rxns_alt = strrep(common_rxns_alt,'Bi_','');      
    
    bdrs_remi={};
    fields_ratios = fields(ratios);
    for i = 1:length(fields_ratios)
        rxns_this_ratio = common_rxns_alt(find(contains(common_rxns_alt,fields_ratios(i))));
        rxns_this_ratio = strrep(rxns_this_ratio,strcat(fields_ratios(i),'_'),'');
        
        if ~isempty(rxns_this_ratio)
            names_ratio = strsplit(fields_ratios{i},'_vs_');
            
            model1 = models.(['model_',names_ratio{1}]);
            model2 = models.(['model_',names_ratio{2}]);
            [~,ind_rxns_1] = ismember(rxns_this_ratio, model1.rxns);
            [~,ind_rxns_2] = ismember(rxns_this_ratio, model2.rxns);
        
            minmax_1 = minmax.(['minmax_',names_ratio{1}]);
            ind_bdrs_1 = ind_rxns_1(find(minmax_1(ind_rxns_1,1)<-1e-6 & minmax_1(ind_rxns_1,2)>1e-6));
            minmax_2 = minmax.(['minmax_',names_ratio{2}]);
            ind_bdrs_2 = ind_rxns_2(find(minmax_2(ind_rxns_2,1)<-1e-6 & minmax_2(ind_rxns_2,2)>1e-6));
    
            bdrs_remi = [bdrs_remi;strcat(names_ratio{1},'_',model1.rxns(ind_bdrs_1));strcat(names_ratio{2},'_',model2.rxns(ind_bdrs_2))];
        end
    end
    bdrs_remi = unique(bdrs_remi);

end

