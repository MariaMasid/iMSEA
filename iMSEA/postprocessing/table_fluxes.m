function table_fluxes(project, stats_type, wt_name, mut_name, path_save)

% function to generate a table with reactions and flux ratios by subsystems
% from iMSEA samples
    
    load(['./output/',project,'/WS5_remi_model_for_sampling.mat'],'model');
    load(['./output/',project,'/samples/remi_model_and_samples.mat'])

    % make sure the subsystems are correct based on the GEM
    model_recon3 = load('./models/GEM_Recon3_thermocurated_redHUMAN');
    model_recon3 = model_recon3.model;
    model_recon3 = genes_HGNC(model_recon3);
    [~,ii] = ismember(model.rxns,model_recon3.rxns);
    model.subSystems = model_recon3.subSystems(ii);


    samples_WT = samples(find(startsWith(model_remi.rxns,wt_name)),:);
    samples_MUT = samples(find(startsWith(model_remi.rxns,mut_name)),:);
    ratio_samples = abs(samples_MUT)./abs(samples_WT);

    if strcmp(stats_type,'mean')
        for i = 1:length(ratio_samples(:,1))
            ratio_MUTvsWT(i,1) = mean(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_MUTvsWT(find(isnan(ratio_MUTvsWT))) = 1;
    elseif strcmp(stats_type,'median')
        for i = 1:length(ratio_samples(:,1))
            ratio_MUTvsWT(i,1) = median(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_MUTvsWT(find(isnan(ratio_MUTvsWT))) = 1;
    end


    names_rxns = strrep(model_remi.rxns(find(startsWith(model_remi.rxns,wt_name))),wt_name,'');

    [~,ii]=ismember(names_rxns,model.rxns);

    table = [{'reactions'} {'ratio fluxes'} {'subsystems'}; names_rxns num2cell(ratio_MUTvsWT) model.subSystems(ii)];

    writecell(table,path_save)
