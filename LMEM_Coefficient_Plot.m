%% LME coefficient plot

subscore_name=["Bradykinesia","Rigidity","Tremor","Axial"];
taskColors = [0.1588, 0.1451, 0.2275; 0.7647, 0.7490, 0.6000; 0.2980, 0.5137, 0.4784];
coef_tot = load('coef_matrix');

figure
for sp=1:length(tasknames)
    subplot(length(tasknames),1,sp)
    bar(subscore_name,coef_tot{sp}(1:length(subscore_name)),'FaceColor',taskColors(sp, :), 'EdgeColor','none')
    ylabel(tasknames{sp})
    ylim([0 0.8])
    box off
    set(gca, 'LineWidth', 1, 'FontSize', 10, 'FontWeight', 'bold');

end


%% LME coefficient plot (with MA LA WFE)
tasknames_wMLA={"S2S","S2W","WFE","WFE-LA","WFE-MA"};
subscore_name=["Bradykinesia","Rigidity","Tremor","Axial"];
taskColors = [0.1588, 0.1451, 0.2275; 0.7647, 0.7490, 0.6000; 0.2980, 0.5137, 0.4784; 0.2086, 0.3596, 0.3349;0.5066, 0.8733, 0.8133];
betacoef = load('coef_matrix_MALA');

figure
for sp=1:length(tasknames_wMLA)
    subplot(length(tasknames_wMLA),1,sp)
    bar(subscore_name,betacoef(sp,:),'FaceColor',taskColors(sp, :), 'EdgeColor','none')
    ylabel(tasknames_wMLA{sp})
    ylim([0 0.8])
    box off
    set(gca, 'LineWidth', 1, 'FontSize', 10, 'FontWeight', 'bold');

end


%% LME coefficient plot (with MA, LA, and combined WFE outlined bars)
tasknames_wMLA = {"S2S","S2W","WFE","WFE-LA","WFE-MA"};
subscore_name = ["Bradykinesia","Rigidity","Tremor","Axial"];
taskColors = [0.1588, 0.1451, 0.2275; 
              0.7647, 0.7490, 0.6000; 
              0.2980, 0.5137, 0.4784; 
              0.2086, 0.3596, 0.3349;
              0.3874, 0.6678, 0.6219];

betacoef = [
    0.68131   0.37488   0.1879    0.092488;  % (S2S)
    0.7243    0.50124   0.1227    0.25726;   % (S2W)
    0.55963   0.21573   0.10795   0.078505;  % (WFE)
    0.74973   0.29314   0.088545  0.17911;   % (WFE-LA)
    0.43692   0.21103   0.14461   0.0057971; % (WFE-MA)
];

SE_values = [
    0.16269    0.12381    0.088897    0.076223;   % (S2S)
    0.19357    0.1643     0.084954    0.087892;   % (S2W)
    0.12032    0.092411   0.065097    0.050749;   % (WFE)
    0.15391    0.11158    0.094331    0.071996;   % (WFE-LA)
    0.15511    0.12106    0.090987    0.074534;   % (WFE-MA)
];

x = 1:length(subscore_name); % Explicit numeric positions for alignment
combinedBarWidth = 0.6; % Width of combined WFE bars (and S2S, S2W bars)
groupedBarWidth = 0.2; % Narrower width for LA and MA bars
offset = 0.15; % Offset for LA and MA bars from center

figure

% Plot first two subplots (S2S, S2W) with consistent bar width and SE error bars
for sp = 1:2
    subplot(3,1,sp)
    bar(x, betacoef(sp,:), combinedBarWidth, 'FaceColor', taskColors(sp,:), 'EdgeColor','none'); hold on;
    errorbar(x, betacoef(sp,:), SE_values(sp,:), 'k', 'LineStyle','none', 'LineWidth',1.2, 'CapSize',10, 'HandleVisibility','off');
    ylabel(tasknames_wMLA{sp})
    ylim([0 1])
    box off
    set(gca, 'TickLength', [0 0], 'xtick', x, 'xticklabel', subscore_name, ...
        'LineWidth', 1, 'FontSize', 10, 'FontWeight', 'bold');
    hold off;
end

% Third subplot: WFE with narrower LA, MA bars and combined outlined bars with SE
subplot(3,1,3)

% Extract data clearly
WFE_combined = betacoef(3,:); % WFE combined
WFE_LA = betacoef(4,:);       % WFE-LA
WFE_MA = betacoef(5,:);       % WFE-MA
SE_combined = SE_values(3,:);
SE_LA = SE_values(4,:);
SE_MA = SE_values(5,:);

hold on

% Plot narrower LA bars (left side) with smaller SE error bars
hLA = bar(x - offset, WFE_LA, groupedBarWidth, 'FaceColor', taskColors(4,:), 'EdgeColor','none');
errorbar(x - offset, WFE_LA, SE_LA, 'k', 'LineStyle','none', 'LineWidth',1.0, 'CapSize',6, 'HandleVisibility','off');

% Plot narrower MA bars (right side) with smaller SE error bars
hMA = bar(x + offset, WFE_MA, groupedBarWidth, 'FaceColor', taskColors(5,:), 'EdgeColor','none');
errorbar(x + offset, WFE_MA, SE_MA, 'k', 'LineStyle','none', 'LineWidth',1.0, 'CapSize',6, 'HandleVisibility','off');

% Overlay combined WFE as outlined bars (no fill, thick black outline) exactly centered with standard SE error bars
hCombined = bar(x, WFE_combined, combinedBarWidth, 'FaceColor','none', 'EdgeColor','k', 'LineWidth',1.5);
errorbar(x, WFE_combined, SE_combined, 'k', 'LineStyle','none', 'LineWidth',1.2, 'CapSize',10, 'HandleVisibility','off');

% Formatting
set(gca, 'TickLength', [0 0], 'xtick', x, 'xticklabel', subscore_name)
ylabel('WFE (LA, MA, combined)')
ylim([0 1])
box off
set(gca, 'LineWidth', 1, 'FontSize', 10, 'FontWeight', 'bold');

% Add legend clearly inside the figure, labeling ONLY the bars
legend([hLA, hMA, hCombined], {'WFE-LA','WFE-MA','WFE combined'},'Location','northeast','FontSize',7)

hold off
