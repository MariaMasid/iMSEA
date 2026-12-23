function iMSEA_MTs_enrichment(model,parameters,path_save)

    %% run iMSEA metabolic tasks enrichment analysis
    load('thermoData_Recon3.mat')
    
    % dont force fluxes and set to 0 tolerance fluxes  
    model.lb(find(model.lb>0))=0;
    model.ub(find(model.ub<0))=0;
    model.lb(find(abs(model.lb)<1e-6)) = 0;
    model.ub(find(abs(model.ub)<1e-6)) = 0;

    model_orig = model;
    for mt = 1:length(parameters.metabolic_tasks(:,1))
        % initialize model
        model = model_orig;
        
        % define tasks
        if strcmp(parameters.metabolic_tasks{mt},'growth')
            model = add_growth_reactions(model,thermoData_Recon3);
            tasks = {'protein_c';'lipid_c';'rna_c';'dna_c'};
        elseif strcmp(parameters.metabolic_tasks{mt},'energy')
            tasks = {'atp_c';'atp_m'};
        elseif strcmp(parameters.metabolic_tasks{mt},'ros')
            tasks = {'o2s_m';'h2o2_m'};
        elseif strcmp(parameters.metabolic_tasks{mt},'warburg effect')
            tasks = {'lac_L_c'};
        elseif strcmp(parameters.metabolic_tasks{mt},'glutamine addiction')
            tasks = {'glu_L_c'};
        elseif strcmp(parameters.metabolic_tasks{mt},'manually_defined_tasks')
            tasks = parameters.metabolic_tasks{mt,2};
        else
            error('metabolic task not defined. Please add it.')
        end

        % obtain the minimal-networks (MiNs)
        for t = 1:length(tasks)
            minimalNetworksTask(model,tasks{t},parameters,thermoData_Recon3,path_save);
        end

    end

    
end





