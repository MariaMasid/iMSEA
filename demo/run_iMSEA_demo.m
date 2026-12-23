clear;clc;restoredefaultpath;
addpath(genpath('/PATH/TO/matTFA/'));
addpath(genpath('/PATH/TO/cplex/'));
changeCobraSolver('cplex_direct', 'LP');
addpath(genpath('../'));


%% load demo model and synthetic gene expression data
load('./models/demo_model.mat')
load('./data/demo_expression_data.mat')


%% 1. run iMSEA metabolic state analysis:
parameters.project = 'demo_glycolysis'; % name output folder for project
parameters.threshold = 1.3;             % fold change threshold
parameters.p_thr_values = 0.05;         % p-value threshold
parameters.conditions = {'MUT';'WT'};   % names of conditions
parameters.d_lb = [36;36];              % doubling time for conditions in hours (d) => growth_rate = ln(2)/d
parameters.d_ub = [24;24];              % doubling time for conditions in hours (d) => growth_rate = ln(2)/d
parameters.ratios = {'MUT_vs_WT'};      % ratios for integration A_vs_B => ratio A/B
parameters.ATPM_lb = 0.5;               % lower bound for ATPM (normally based on physiology)
parameters.time_limit = 300;            % time limit for solver
parameters.num_alt = 1e4;               % number of alternatives for data integration

parameters.nWarmupPoints_per_rxn = 3;   % number of warmup points per reaction
parameters.nStepsPerPoint = 500;        % number of steps per point
parameters.nPointsPerFile = 1000;       % number of samples saved in each file
parameters.nPointsReturned = 1000;      % total number of samples 

iMSEA_metabolic_state(demo_model,demo_expression_data,parameters)

%% 1a. Postprocess metabolic state results
load(['./output/',parameters.project,'/samples/remi_model_and_samples']);
load(['./output/',parameters.project,'/WS2_remi_model.mat'], 'common_rxns_alt');

n_rxns = length(model_remi.rxns);
for i = 1:size(samples,2)
    samples_ratio(:,i) = samples(1:n_rxns/2,i)./samples(n_rxns/2+1:n_rxns,i);
end

metabolic_state_reactions = [demo_model.rxns num2cell(zeros(length(demo_model.rxns),1)) num2cell(mean(log2(samples_ratio),2))];
metabolic_state_reactions(find(ismember(demo_model.rxns,strrep(common_rxns_alt,'Bi_MUT_vs_WT_',''))),2) = num2cell(1);

%% 1b. Plot metabolic state results
plot_metabolic_state(metabolic_state_reactions,parameters.project);


%% 2. run iMSEA metabolic task enrichment analysis
parameters_MT.project = 'demo_glycolysis';      % name output folder for project
parameters_MT.num_altMiNs = 10;                 % number of alternative Minimal Networks
parameters_MT.size_MiNs = 1.5;                  % size of minimal networks in format Smin+i, Smin = minimal size
parameters_MT.time_limit = 300;                 % time limit
parameters_MT.CplexParameters = 'LCSBDefault';  % parameters for FBA/TFA solver
parameters_MT.perc_task = 0.90;                 % percentage of max flux for generation of MiNs for MT

load(['./output/',parameters_MT.project,'/WS5_remi_model_for_sampling'],'model')
path_save = ['./output/',parameters_MT.project,'/minea'];    

% MT: lactate production
parameters_MT.metabolic_tasks = {'manually_defined_tasks'};
parameters_MT.metabolic_tasks{1,2} = {'lac_L_c'};
iMSEA_MTs_enrichment(model,parameters_MT,path_save)

%% 2a. Postprocessing
load(['./output/',parameters_MT.project,'/minea/MiNs/table_MiNs_lac_L_c.mat'])
table_MiNs_lac_L_c = [{'alternative_1'} {'alternative 2'};table_MiNs{1,2}{1,1}(:,1) table_MiNs{1,2}{2,1}(:,1)];

%% 2b. Plot flux-based metabolic task alternatives
alternatives = { ...
    table_MiNs{1,2}{1,1}(:,1), ...
    table_MiNs{1,2}{2,1}(:,1)};

plot_MiN_flux_heatmap(model_remi, samples_ratio, alternatives,parameters_MT.project);



%% Demo visualization functions

function plot_metabolic_state(metabolic_state_reactions,project)

    rxnNames = metabolic_state_reactions(:,1);
    hasData = cell2mat(metabolic_state_reactions(:,2));
    meanLog2FC = cell2mat(metabolic_state_reactions(:,3));
    nRxns = numel(rxnNames);

    % Clip values to [-3, 3] for visualization
    meanLog2FCPlot = max(-3, min(3, meanLog2FC));

    % Sort both heatmaps by mean log2 fold change
    [~, order] = sort(meanLog2FC, 'MissingPlacement', 'last');
    rxnNamesPlot = rxnNames(order);
    hasDataPlot = hasData(order);
    log2FCPlot = meanLog2FCPlot(order);

    % Create heatmaps
    figure('Color', 'w', 'Position', [100 100 1100 750]);

    % Heatmap 1: data integration status
    ax1 = subplot(1, 2, 1);
    imagesc(ax1, hasDataPlot);
    colormap(ax1, [0.92 0.92 0.92; 0.25 0.60 0.45]);
    clim(ax1, [0 1]);

    title(ax1, 'Data integration', 'FontWeight', 'bold');
    xlabel(ax1, 'Integrated');
    ylabel(ax1, 'Reaction');
    xticks(ax1, 1);
    xticklabels(ax1, {'Status'});
    yticks(ax1, 1:nRxns);
    yticklabels(ax1, rxnNamesPlot);

    set(ax1, 'TickLabelInterpreter', 'none', 'FontSize', 8, 'TickLength', [0 0], 'YDir', 'reverse', 'Box', 'off');

    cb1 = colorbar(ax1);
    cb1.Ticks = [0.25 0.75];
    cb1.TickLabels = {'0: No', '1: Yes'};

    % Heatmap 2: mean log2 fold change
    ax2 = subplot(1, 2, 2);
    imagesc(ax2, log2FCPlot);
    clim(ax2, [-3 3]);

    % Diverging blue-white-red color map
    n = 128;
    blue = [0.23 0.40 0.67];
    white = [1 1 1];
    red = [0.70 0.18 0.20];

    lowerMap = [linspace(blue(1), white(1), n)', ...
                linspace(blue(2), white(2), n)', ...
                linspace(blue(3), white(3), n)'];

    upperMap = [linspace(white(1), red(1), n)', ...
                linspace(white(2), red(2), n)', ...
                linspace(white(3), red(3), n)'];

    colormap(ax2, [lowerMap; upperMap]);

    title(ax2, 'Mean log_2 fold change', 'FontWeight', 'bold');
    xlabel(ax2, 'log_2FC');
    xticks(ax2, 1);
    xticklabels(ax2, {'Mean'});
    yticks(ax2, 1:nRxns);
    yticklabels(ax2, rxnNamesPlot);

    set(ax2, 'TickLabelInterpreter', 'none', 'FontSize', 8, 'TickLength', [0 0], 'YDir', 'reverse', 'Box', 'off');

    cb2 = colorbar(ax2);
    cb2.Ticks = -3:1:3;
    cb2.Label.String = 'Mean log_2FC';

    linkaxes([ax1 ax2], 'y');
    sgtitle('Reaction-level metabolic state', 'FontWeight', 'bold', 'FontSize', 14);

    % Save figure as PNG
    fig = gcf;   
    fig.Units = 'inches';
    fig.Position(3) = 6;   % Width in inches
    fig.Position(4) = 8;   % Height in inches
    
    exportgraphics(fig, fullfile(['./output/',project,'/figures'], 'metabolic_state_heatmap.png'), 'Resolution', 300);
    

end


function plot_MiN_flux_heatmap(model_remi, samples_ratio, alternatives, project)
    
    nRxns = size(samples_ratio, 1);

    rxnNames = string(model_remi.rxns(1:nRxns));
    rxnNames = regexprep(rxnNames, '^MUT_', '');

    log2FC = log2(samples_ratio);
    log2FC(~isfinite(log2FC)) = NaN;

    avgLog2FC = mean(log2FC, 2, 'omitnan');

    % Identify reactions in each alternative

    nAlt = numel(alternatives);
    altRxns = cell(nAlt, 1);

    for a = 1:nAlt
        altRxns{a} = string(alternatives{a}(:));
        altRxns{a} = regexprep(altRxns{a}, '^(MUT|WT)_', '');
        altRxns{a} = altRxns{a}(altRxns{a} ~= "");
    end

    % Plot the union of reactions across all alternatives
    allRxns = unique(vertcat(altRxns{:}), 'stable');

    % Remove reaction IDs not present in the model
    allRxns = allRxns(ismember(allRxns, rxnNames));

    % Build heatmap data and membership matrix
    nPlotRxns = numel(allRxns);

    heatmapData = NaN(nPlotRxns, nAlt);
    isMember = false(nPlotRxns, nAlt);

    for a = 1:nAlt
        [present, ~] = ismember(allRxns, altRxns{a});
        isMember(:, a) = present;

        validIdx = find(present);

        [~, rxnIdx] = ismember(allRxns(validIdx), rxnNames);

        heatmapData(validIdx, a) = avgLog2FC(rxnIdx);
    end

    % Plot heatmap

    figure('Color', 'w');
    % Replace non-finite values temporarily for plotting
    plotData = heatmapData;
    plotData(~isfinite(plotData)) = 0;

    h = imagesc(plotData);
    set(h, 'AlphaData', double(isMember));
    ax = gca;
    ax.Color = [0.75 0.75 0.75];  % Grey = absent from alternative

    % Define blue-white-red colour map
    n = 128;
    blue  = [0.23 0.40 0.67];
    white = [1.00 1.00 1.00];
    red   = [0.70 0.18 0.20];

    cmap1 = [linspace(blue(1), white(1), n)', ...
             linspace(blue(2), white(2), n)', ...
             linspace(blue(3), white(3), n)'];

    cmap2 = [linspace(white(1), red(1), n)', ...
             linspace(white(2), red(2), n)', ...
             linspace(white(3), red(3), n)'];

    colormap([cmap1; cmap2]);
    clim([-3 3]);

    % Configure axes and labels
    yticks(1:nPlotRxns);
    yticklabels(allRxns);

    xticks(1:nAlt);
    xticklabels(arrayfun(@(a) sprintf('Alternative %d', a), 1:nAlt, 'UniformOutput', false));

    set(gca, 'YDir', 'reverse', 'TickLabelInterpreter', 'none', 'TickLength', [0 0], 'Box', 'off');

    xlabel('Alternative minimal networks');
    ylabel('Reaction');
    title('Average log_2 MUT/WT flux');

    % Add colour bar
    cb = colorbar;
    cb.Label.String = 'Average log_2(MUT/WT flux)';
    cb.Ticks = -3:1:3;

    % Add legend entry explaining grey cells
    hold on;
    hAbsent = patch(NaN, NaN, [0.75 0.75 0.75], 'EdgeColor', 'none');
    legend(hAbsent, {'Reaction absent from alternative'}, 'Location', 'southoutside', 'Box', 'off');

    % Add white borders between heatmap cells
    for x = 0.5:1:(nAlt + 0.5)
        xline(x, 'w-', 'LineWidth', 1, 'HandleVisibility', 'off');
    end

    for y = 0.5:1:(nPlotRxns + 0.5)
        yline(y, 'w-', 'LineWidth', 0.5, 'HandleVisibility', 'off');
    end

    hold off;

    % Save figure as PNG
    fig = gcf;   
    fig.Units = 'inches';
    fig.Position(3) = 4;   % Width in inches
    fig.Position(4) = 8;   % Height in inches
    
    exportgraphics(fig, fullfile(['./output/',project,'/figures'], 'min_flux_heatmap.png'), 'Resolution', 300);

end



