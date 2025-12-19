%% Resting beta analysis & ploting (for all Sit-to-Stand, Stand-to-Walk, and repetitive wrist flexion/extension)

dataDir='C:\Users\seog\Desktop\Data';
datafile={'beta_updrs3_all'};% Master file containing beta power values and other scores (UPDRS III scores and Acceleration Index) for all participants
tasknames={'Sit2Stand','Stand2Walk','WFE'};
allRestBetaValues = [];
allRestTaskLabels = [];

for t=1:length(tasknames)
    fname=strcat(datafile, '_', tasknames{t});
    datapath= fullfile(dataDir,fname);
    mainData{t}=readtable(datapath{1});
    subnumuniq{t}=unique(mainData{t}.PatientNumber);
end

rest_avg=nan([1,16]);
rest_std=nan([1,16]);

for s=1:16
    restingBtemp=[];
    for t2=1:length(tasknames)
        if ismember(s,subnumuniq{t2})
            restingBtemp=[restingBtemp; mainData{t2}.RestBeta(mainData{t2}.PatientNumber==s)];
        end
    end
    if ~isempty(restingBtemp)
        rest_avg(s)=mean(restingBtemp);
        rest_std(s)=std(restingBtemp);
    end
end

for t=1:length(tasknames)
    for s=1:length(subnumuniq{t})
        subtemp=subnumuniq{t}(s);
        mainData{t}.RestBeta(mainData{t}.PatientNumber==subtemp)=(mainData{t}.RestBeta(mainData{t}.PatientNumber==subtemp)-rest_avg(subtemp))/rest_std(subtemp);
    end
    allRestBetaValues = [allRestBetaValues; mainData{t}.RestBeta];
    allRestTaskLabels = [allRestTaskLabels; repmat({tasknames{t}}, height(mainData{t}), 1)];
end

taskColors = [0.1588, 0.1451, 0.2275; 0.7647, 0.7490, 0.6000; 0.2980, 0.5137, 0.4784];
taskColors2 = [0.2980, 0.5137, 0.4784 ;0.7647, 0.7490, 0.6000;0.1588, 0.1451, 0.2275];

figure;
boxplot(allRestBetaValues, allRestTaskLabels, 'Notch', 'off', 'Labels', tasknames, 'Widths', 0.5, 'Symbol', '');
hold on;

% Overlay scatter plot with random jitter
numTasks = length(tasknames);
for t = 1:numTasks
    taskData = allRestBetaValues(strcmp(allRestTaskLabels, tasknames{t}));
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
    taskData = allRestBetaValues(strcmp(allRestTaskLabels, tasknames{t}));
    meanValue = mean(taskData);
    stdValue = std(taskData);
    fprintf('%s: Mean = %.2f, Std = %.2f\n', tasknames{t}, meanValue, stdValue);
end


% Prepare data table for LMEM analysis (resting beta)
restDataTable = table(allRestBetaValues, categorical(allRestTaskLabels), ...
    'VariableNames', {'RestBeta', 'Task'});

% Add Participant IDs to the data table
ParticipantIDs = [];
for t = 1:length(tasknames)
    ParticipantIDs = [ParticipantIDs; mainData{t}.PatientNumber];
end
restDataTable.PatientNumber = categorical(ParticipantIDs);

% Fit Linear Mixed-Effects Model (LMEM) for Resting Beta Power
restLME = fitlme(restDataTable, 'RestBeta ~ Task + (1|PatientNumber)');
disp(restLME);

% Display fixed effects coefficients and statistics
fixedEffectsResults = dataset2table(restLME.Coefficients);
disp('Fixed Effects Coefficients (Resting Beta Power):');
disp(fixedEffectsResults);

% Perform pairwise comparisons between tasks using contrasts
disp('Pairwise comparisons (Resting Beta Power, Bonferroni corrected):');

% Sit2Stand vs Stand2Walk
[p1,~,DF1] = coefTest(restLME, [0 1 0]);
beta1 = fixedEffectsResults.Estimate(2);
SE1 = fixedEffectsResults.SE(2);
CI1 = [beta1 - 1.96*SE1, beta1 + 1.96*SE1];
t1 = beta1 / SE1;
p1_corr = min(p1 * 3, 1);
fprintf('Sit2Stand vs Stand2Walk: β = %.3f [%.3f, %.3f], t(%d) = %.2f, corrected p = %.4f\n', ...
    beta1, CI1(1), CI1(2), DF1, t1, p1_corr);

% Sit2Stand vs WFE
[p2,~,DF2] = coefTest(restLME, [0 0 1]);
beta2 = fixedEffectsResults.Estimate(3);
SE2 = fixedEffectsResults.SE(3);
CI2 = [beta2 - 1.96*SE2, beta2 + 1.96*SE2];
t2 = beta2 / SE2;
p2_corr = min(p2 * 3, 1);
fprintf('Sit2Stand vs WFE: β = %.3f [%.3f, %.3f], t(%d) = %.2f, corrected p = %.4f\n', ...
    beta2, CI2(1), CI2(2), DF2, t2, p2_corr);

% Stand2Walk vs WFE
[p3,~,DF3] = coefTest(restLME, [0 1 -1]);
beta3 = beta1 - beta2;
SE3 = sqrt(SE1^2 + SE2^2);
CI3 = [beta3 - 1.96*SE3, beta3 + 1.96*SE3];
t3 = beta3 / SE3;
p3_corr = min(p3 * 3, 1);
fprintf('Stand2Walk vs WFE: β = %.3f [%.3f, %.3f], t(%d) = %.2f, corrected p = %.4f\n', ...
    beta3, CI3(1), CI3(2), DF3, t3, p3_corr);
