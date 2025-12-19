%% Beta vs Other Variables (UPDRS III, Acceleration Index(for Sit-to-Stand and Stand-to-Walk)) Regression Analysis (Linear mixed effect model)

dataDir='C:\Users\seog\Desktop\Data';
datafile={'beta_updrs3_all'}; % Master file containing beta power (desynchronization) values and other scores (UPDRS III scores and Acceleration Index(for Sit-to-Stand and Stand-to-Walk)) for all participants
tasknames={'Sit2Stand','Stand2Walk','WFE'};
ylabelnames={'UPDRS III Total Score', 'Subscore (Axial)', 'Subscore (Tremor)', 'Subscore (Rigidity)', 'Subscore (Bradykinesia)', 'Acceleration Index'};
allBetaValues = [];
allTaskLabels = [];

for t=1:length(tasknames)
    fname=strcat(datafile, '_', tasknames{t});
    datapath= fullfile(dataDir,fname);
    mainData=readtable(datapath{1});
    allBetaValues = [allBetaValues; mainData.Beta];
    allTaskLabels = [allTaskLabels; repmat({tasknames{t}}, height(mainData), 1)];

    betacolind=6; % Beta value column index
    colind=41:46; % UPDRSIII score column index ('Total Score', 'Subscore (Axial)', 'Subscore (Tremor)', 'Subscore (Rigidity)', 'Subscore (Bradykinesia)')
    betaRange = linspace(min(mainData.Beta), max(mainData.Beta), length(mainData.Beta))';
    statmat=nan([2,length(colind)]);

    for c=colind

        model1 = fitlme(mainData, [mainData.Properties.VariableNames{c} ' ~ Beta + (Beta|PatientNumber)']);
        statmat(1, c-colind(1)+1) = model1.Coefficients.Estimate(2);
        statmat(2, c-colind(1)+1) = model1.Coefficients.pValue(2);

        figure;
        plot(mainData.Beta, mainData{:, c}, 'o', 'MarkerFaceColor', [0.1588, 0.1451, 0.2275], 'MarkerEdgeColor', 'none','MarkerSize', 8);
        hold on;
        predData = mainData(1:length(betaRange), :);
        predData.Beta = betaRange; 
        predData.PatientNumber = repmat(mainData.PatientNumber(1), length(betaRange), 1); 
        [fixedEffects1, CI1] = predict(model1, predData, 'Conditional', false);
        plot(betaRange, fixedEffects1, '-', 'LineWidth', 2);
        fill([betaRange; flipud(betaRange)], [CI1(:, 1); flipud(CI1(:, 2))], [0.8, 0.8, 0.8], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        set(gca, 'LineWidth', 1.5, 'FontSize', 14, 'FontWeight', 'bold');
        xlabel('Beta Power (normalized)');
        ylabel(ylabelnames{c-colind(1)+1});
        box off;
        hold off;
        xlim([-12 4])
    end
    coef_tot{t}=statmat(1,end:-1:1);
    p_tot{t}=statmat(2,end:-1:1);
end