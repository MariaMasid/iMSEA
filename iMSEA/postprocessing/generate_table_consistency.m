function generate_table_consistency(project,p_thr_values,condition,color_limits)

model = load(['./output/',project,'/WS1_build_REMImodel_signif_1'],'model');
model = model.model;

% make sure the subsystems are correct based on the GEM
model_recon3 = load('./models/GEM_Recon3_thermocurated_redHUMAN');
model_recon3 = model_recon3.model;
model_recon3 = genes_HGNC(model_recon3);
[~,ii] = ismember(model.rxns,model_recon3.rxns);
model.subSystems = model_recon3.subSystems(ii);


table_dereg = [{'p-value threshold'} {'rxns dereg'} {'rxns ratio'} {'rxns_consistent'}];
for i = 1:length(p_thr_values)
    ws = load(['./output/',project,'/WS1_build_REMImodel_signif_',num2str(i),'.mat']);
    table_dereg = [table_dereg;{p_thr_values(i)} ...
                   {ws.rxns_dereg.(condition)} ...
                   {ws.ratio_dereg.(condition)} ...
                   {strrep(ws.common_rxns_alt,['Bi_',condition,'_'],'')}];
end
clear ws

% table of rxns deregulated and consistency
table_dereg2 = table_dereg{end,2}'; % max number rxns deregulated
for i = 1:length(p_thr_values)
    [~,ii] = ismember(table_dereg{i+1,2},table_dereg2);
    table_dereg2(ii,i+1) = num2cell(log2(table_dereg{i+1,3}));
end
for i = 1:length(p_thr_values)
    table_dereg2(:,end+1) = num2cell(ismember(table_dereg2(:,1),table_dereg{i+1,end}));
end
table_dereg2 = [{'rxns dereg'} {'ratio - p<0.05'} {'consistency - p<0.05'}; table_dereg2];


% table of subsystems deregulated and consistency
[~,jj] = ismember(table_dereg2(2:end,1),model.rxns);
tt_aux = [table_dereg2(2:end,:) model.subSystems(jj)];
table_subsyst = unique(model.subSystems(jj));

for i = 1:length(table_subsyst(:,1))
    table_subsyst(i,2) = num2cell(length(find(ismember(model.subSystems,table_subsyst(i,1)))));
    table_subsyst(i,3) = num2cell(length(find(ismember(tt_aux(:,4),table_subsyst(i,1)))));
    table_subsyst(i,4) = num2cell(length(find(ismember(tt_aux(find(cell2mat(table_dereg2(2:end,end))==1),4),table_subsyst(i,1)))));
    ind_rxns_ss = find(ismember(tt_aux(:,4),table_subsyst(i,1)));
    table_subsyst(i,5) = {tt_aux(ind_rxns_ss(find(cell2mat(tt_aux(ind_rxns_ss,3)))),2)};
end

table_subsyst = [{'subsystem'} {'total rxns'} {'rxns dereg'} {'rxns consistent'} {'ratios'};table_subsyst];

table_subsyst(:,6) = [{'coverage'};num2cell(cell2mat(table_subsyst(2:end,4))./cell2mat(table_subsyst(2:end,2)))];

tt = sortrows(table_subsyst(2:end,:),[6,2],'ascend');
tt(find(cell2mat(tt(:,2))<5),:)=[];

% bar graph %coverage consistent
figure;
barh([cell2mat(tt(:,6)) cell2mat(tt(:,3))./cell2mat(tt(:,2))-cell2mat(tt(:,6))],'stacked')
yticks(1:length(tt(:,6)))
yticklabels(tt(:,1))

saveas(gcf, ['./output/',project,'/figures/',condition,'_coverage_subsystem.svg'])

cmap_custom = custom_color_clustergram('green');
figure;
heatmap({'num. rxns'},tt(:,1),cell2mat(tt(:,2)),'ColorMap',cmap_custom)
grid off

saveas(gcf, ['./output/',project,'/figures/',condition,'_size_subsystem.svg'])

num_rxns = cell2mat(tt(:,2));
num_rxns(find(num_rxns<=10)) = 10;
num_rxns(find(num_rxns>10 & num_rxns<=50)) = 50;
num_rxns(find(num_rxns>50 & num_rxns<=100)) = 100;
num_rxns(find(num_rxns>100 & num_rxns<=200)) = 200;
num_rxns(find(num_rxns>200)) = 300;
figure;
heatmap({'num. rxns'},tt(:,1),num_rxns,'ColorMap',cmap_custom,'ColorLimits',[-10 300])
grid off

saveas(gcf, ['./output/',project,'/figures/',condition,'_size_subsystem2.svg'])

cmap_custom = custom_color_clustergram('red-blue');
figure;
idx = find(~cellfun(@isempty, tt(:,5)), 1, 'first');
for i=idx:length(tt(:,1))
    subplot(length(tt(:,1))-idx+1,1,i-idx+1)
    ax=heatmap(strcat('rxns_',string(1:length(tt{i,5}))),tt(i,1),sort(cell2mat(tt{i,5}))','ColorMap',cmap_custom,'ColorLimits',color_limits);
%     grid off
    ax=gca;   
    ax.XDisplayLabels=repmat({''} ,1,length(tt{i,5}));
end

saveas(gcf, ['./output/',project,'/figures/',condition,'_dereg_subsystem.svg'])

end
   
    
   