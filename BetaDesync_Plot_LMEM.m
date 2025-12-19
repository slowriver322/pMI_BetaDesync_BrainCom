%% Beta Desynchronization Plotting and LMEM Analysis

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
end

% Define task colors
taskColors = [0.1588, 0.1451, 0.2275; 0.7647, 0.7490, 0.6000; 0.2980, 0.5137, 0.4784];
taskColors2 = [0.2980, 0.5137, 0.4784; 0.7647, 0.7490, 0.6000; 0.1588, 0.1451, 0.2275];

% Create box plot
figure;
boxplot(allBetaValues, allTaskLabels, 'Notch', 'off', 'Labels', tasknames, 'Widths', 0.5, 'Symbol', '');
hold on;

% Overlay scatter plot with random jitter
numTasks = length(tasknames);
for t = 1:numTasks
    taskData = allBetaValues(strcmp(allTaskLabels, tasknames{t}));
    jitter = (rand(size(taskData)) - 0.5) * 0.2; % Random jitter within [-0.1, 0.1]
    scatter(repmat(t, size(taskData)) + jitter, taskData, 36, 'filled', 'MarkerFaceColor', taskColors(t, :), 'MarkerFaceAlpha', 0.5);
end

% Customize box plot appearance
h = findobj(gca, 'Tag', 'Box');
for j = 1:length(h)
    patch(get(h(j), 'XData'), get(h(j), 'YData'), taskColors2(j, :), 'FaceAlpha', 0.2, 'EdgeColor', taskColors2(j, :), 'LineWidth', 2);
end

% Customize other box plot elements
set(findobj(gca, 'Tag', 'Median'), 'Color', 'k', 'LineWidth', 2);
set(findobj(gca, 'Tag', 'Whisker'), 'LineStyle', '-', 'LineWidth', 2, 'Color', 'k');
set(findobj(gca, 'Tag', 'Cap'), 'LineWidth', 2, 'Color', 'k');
set(findobj(gca, 'Tag', 'Outliers'), 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k');

% Customize max and min lines (whiskers)
hWhiskers = findobj(gca, 'Tag', 'Whisker');
for j = 1:length(hWhiskers)
    set(hWhiskers(j), 'LineWidth', 2);
end

set(gca, 'LineWidth', 1.5, 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Beta Power (normalized)');
box off;
hold off;

% Calculate and display mean and standard deviation for each task
disp('Mean and Standard Deviation for each task:');
for t = 1:numTasks
    taskData = allBetaValues(strcmp(allTaskLabels, tasknames{t}));
    meanValue = mean(taskData);
    stdValue = std(taskData);
    fprintf('%s: Mean = %.2f, Std = %.2f\n', tasknames{t}, meanValue, stdValue);
end



%% Test if normalized beta power significantly differs from zero using LMEM

for t = 1:length(tasknames)
    % Load data
    fname = strcat(datafile, '_', tasknames{t});
    datapath = fullfile(dataDir, fname);
    mainData = readtable(datapath);

    % Create data table for LMEM
    dataTable = table(mainData.Beta, mainData.PatientNumber, ...
        'VariableNames', {'NormalizedBeta', 'Participant'});

    % Remove data points beyond ±3 SD from mean
    meanBeta = mean(dataTable.NormalizedBeta);
    stdBeta = std(dataTable.NormalizedBeta);
    outlierIdx = abs(dataTable.NormalizedBeta - meanBeta) > 3*stdBeta;
    cleanDataTable = dataTable(~outlierIdx,:);

    % Fit LMEM with random intercept per participant
    lme = fitlme(cleanDataTable, 'NormalizedBeta ~ 1 + (1|Participant)');

    % Extract fixed effect (group mean) and statistics
    [beta,~,stats] = fixedEffects(lme);
    groupMean = beta(1);
    groupSE = stats.SE(1);
    df = stats.DF(1);
    tValue = (groupMean - 0)/groupSE;

    % One-tailed p-value test (testing if mean < 0, indicating beta desynchronization)
    pValue = tcdf(tValue, df, 'upper');

    % Display results clearly
    fprintf('%s: Mean=%.3f, SE=%.3f, t(%d)=%.3f, p=%.4f\n', ...
        tasknames{t}, groupMean, groupSE, df, tValue, pValue);
end