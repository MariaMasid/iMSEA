load('/Users/maria/Dropbox/PROJECTS/2024/iMSEA_new/GIT_FOLDER_iMSEA/output/BRCA1_ovarian_cancer_sites_MUT/WS5_remi_model_for_sampling.mat','model')
load('/Users/maria/Dropbox/PROJECTS/2024/iMSEA_new/GIT_FOLDER_iMSEA/output/BRCA1_ovarian_cancer_sites_MUT/samples/remi_model_and_samples.mat')

model_recon3 = load('./models/GEM_Recon3_thermocurated_redHUMAN');
model_recon3 = model_recon3.model;
model_recon3 = genes_HGNC(model_recon3);
[~,ii] = ismember(model.rxns,model_recon3.rxns);
model.subSystems = model_recon3.subSystems(ii);


cond = 'MUT_A_';
path_save = './reaction_fluxes_subsystems_sites_adnexa.csv';
    ind = find(contains(model_remi.rxns,cond));
    samples_adnexa = samples(ind,:);
    ratio_samples = abs(samples_adnexa)./abs(samples_adnexa);
        for i = 1:length(ratio_samples(:,1))
            ratio_site_vs_A(i,1) = mean(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_site_vs_A(find(isnan(ratio_site_vs_A))) = 1;
    
    names_rxns = strrep(model_remi.rxns(find(startsWith(model_remi.rxns,cond))),cond,'');
    [~,ii]=ismember(names_rxns,model.rxns);
    table = [{'reactions'} {'ratio fluxes'} {'subsystems'}; names_rxns num2cell(ratio_site_vs_A) model.subSystems(ii)];
    writecell(table,path_save)


cond = 'MUT_B_';
path_save = './reaction_fluxes_subsystems_sites_bowel.csv';
    ind = find(contains(model_remi.rxns,cond));
    samples_bowel = samples(ind,:);
    ratio_samples = abs(samples_bowel)./abs(samples_adnexa);
        for i = 1:length(ratio_samples(:,1))
            ratio_site_vs_A(i,1) = mean(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_site_vs_A(find(isnan(ratio_site_vs_A))) = 1;
    
    names_rxns = strrep(model_remi.rxns(find(startsWith(model_remi.rxns,cond))),cond,'');
    [~,ii]=ismember(names_rxns,model.rxns);
    table = [{'reactions'} {'ratio fluxes'} {'subsystems'}; names_rxns num2cell(ratio_site_vs_A) model.subSystems(ii)];
    writecell(table,path_save)


cond = 'MUT_O_';
path_save = './reaction_fluxes_subsystems_sites_omentum.csv';
    ind = find(contains(model_remi.rxns,cond));
    samples_omentum = samples(ind,:);
    ratio_samples = abs(samples_omentum)./abs(samples_adnexa);
        for i = 1:length(ratio_samples(:,1))
            ratio_site_vs_A(i,1) = mean(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_site_vs_A(find(isnan(ratio_site_vs_A))) = 1;
    
    names_rxns = strrep(model_remi.rxns(find(startsWith(model_remi.rxns,cond))),cond,'');
    [~,ii]=ismember(names_rxns,model.rxns);
    table = [{'reactions'} {'ratio fluxes'} {'subsystems'}; names_rxns num2cell(ratio_site_vs_A) model.subSystems(ii)];
    writecell(table,path_save)


cond = 'MUT_P_';
path_save = './reaction_fluxes_subsystems_sites_peritoneum.csv';
    ind = find(contains(model_remi.rxns,cond));
    samples_peritoneum = samples(ind,:);
    ratio_samples = abs(samples_peritoneum)./abs(samples_adnexa);
        for i = 1:length(ratio_samples(:,1))
            ratio_site_vs_A(i,1) = mean(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_site_vs_A(find(isnan(ratio_site_vs_A))) = 1;
    
    names_rxns = strrep(model_remi.rxns(find(startsWith(model_remi.rxns,cond))),cond,'');
    [~,ii]=ismember(names_rxns,model.rxns);
    table = [{'reactions'} {'ratio fluxes'} {'subsystems'}; names_rxns num2cell(ratio_site_vs_A) model.subSystems(ii)];
    writecell(table,path_save)


cond = 'MUT_UQ_';
path_save = './reaction_fluxes_subsystems_sites_uppQuad.csv';
    ind = find(contains(model_remi.rxns,cond));
    samples_uppQuad = samples(ind,:);
    ratio_samples = abs(samples_uppQuad)./abs(samples_adnexa);
        for i = 1:length(ratio_samples(:,1))
            ratio_site_vs_A(i,1) = mean(ratio_samples(i,find(~isinf(ratio_samples(i,:)))));
        end
        ratio_site_vs_A(find(isnan(ratio_site_vs_A))) = 1;
    
    names_rxns = strrep(model_remi.rxns(find(startsWith(model_remi.rxns,cond))),cond,'');
    [~,ii]=ismember(names_rxns,model.rxns);
    table = [{'reactions'} {'ratio fluxes'} {'subsystems'}; names_rxns num2cell(ratio_site_vs_A) model.subSystems(ii)];
    writecell(table,path_save)
