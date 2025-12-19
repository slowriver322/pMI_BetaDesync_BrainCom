%% Beta vs. AccRatio vs. Bradykinesia (for Sit-to-Stand and Stand-to-Walk)

dataDir='C:\Users\seog\Desktop\Data';
datafile={'beta_updrs3_all'}; % Master file containing beta power (desynchronization) values and other scores (UPDRS III scores and Acceleration Index) for all participants
tasknames={'Sit2Stand','Stand2Walk'};

FOGcolor = [
    0.1, 0.2, 0.5; % Default color (blue)
    1.0, 0.5, 0.0; % Orange for 1
    1.0, 0.0, 0.0; % Red for 2
    0.8, 0.7, 0.0; % Dark yellow for 3
    0.6, 0.0, 0.0  % Dark red for 4
];

fname=strcat(datafile, '_', tasknames{1});
datapath= fullfile(dataDir,fname);
mainData=readtable(datapath{1});

% Define the variables
Var1_brady = mainData.Bradykinesia;   % Bradykinesia Subscore
Var2_acc = mainData.AccInd;         % Kinematic
Var3_beta = mainData.Beta;      % Beta Power
FreezingOfGait = mainData.FreezingOfGait; % Freezing of Gait metric

% Create a figure for 3D scatter plot
figure;
hold on;

for i = 1:length(Var1_brady)
    % Determine color based on FreezingOfGait value
    colorIdx = min(max(FreezingOfGait(i), 0), 4) + 1; % Ensure index is within bounds
    dotcolor = FOGcolor(colorIdx, :);
    
    % Plot each point
    scatter3(Var1_brady(i), Var2_acc(i), Var3_beta(i), 100, 'filled', 'MarkerFaceColor', dotcolor, 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.8);
end

% Create 3D scatter plot
% scatter3(Var1_brady, Var2_acc, Var3_beta, 100, 'filled', 'MarkerFaceColor', [0.1, 0.2, 0.5], 'MarkerEdgeColor', 'none','MarkerFaceAlpha', 0.8)
ylabel('Acceleration Index');
xlabel('Bradykinesia Subscore');
zlabel('Beta Power');
% grid on; 
hold on;

% Fit a linear regression plane
X = [ones(length(Var1_brady), 1), Var1_brady, Var2_acc]; 
Y = Var3_beta;
b = regress(Y, X);

% Create a grid for the surface
[xq, yq] = meshgrid(linspace(min(Var1_brady), max(Var1_brady), 20), ...
                    linspace(min(Var2_acc), max(Var2_acc), 20));
zq = b(1) + b(2)*xq + b(3)*yq;

% Add the regression surface (plane) to the 3D plot
surf(xq, yq, zq, 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'FaceColor', [0.8, 0.8, 0.8]);

% Calculate the minimum z value from Var3 for use in projections
min_Z = min(Var3_beta);

% Creating 2D projections on the walls of the 3D plot
% Projection onto the XY Plane
z_proj = min_Z * ones(size(Var1_brady)); % Set z to the minimum value of Var3
scatter3(Var1_brady, Var2_acc, z_proj-0.1, 30, 'filled', 'MarkerFaceColor', [0.6, 0.8, 0.6], 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.3); % Soft green

% Fit regression line for XY projection
p_xy = polyfit(Var1_brady, Var2_acc, 1); % 1st degree polynomial (linear)
y_fit_xy = polyval(p_xy, linspace(min(Var1_brady), max(Var1_brady), 100));
plot3(linspace(min(Var1_brady), max(Var1_brady), 100), y_fit_xy, repmat(min_Z-0.1, 1, 100), ...
      'Color', [0.4, 0.6, 0.4], 'LineWidth', 1.5, 'LineStyle', '-'); % Darker soft green

% Make the line appear more transparent
set(findobj(gca, 'Type', 'line', 'Color', [0.4, 0.6, 0.4]), 'Color', [0.4, 0.6, 0.4, 0.5]);

% Projection onto the XZ Plane
y_proj = min(Var2_acc) * ones(size(Var1_brady)); % Set y to the minimum value of Var2
scatter3(Var1_brady, y_proj-0.1, Var3_beta, 30, 'filled', 'MarkerFaceColor', [0.6, 0.6, 0.8], 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.3); % Soft blue

% Fit regression line for XZ projection
p_xz = polyfit(Var1_brady, Var3_beta, 1); % 1st degree polynomial (linear)
z_fit_xz = polyval(p_xz, linspace(min(Var1_brady), max(Var1_brady), 100));
plot3(linspace(min(Var1_brady), max(Var1_brady), 100), repmat(min(Var2_acc, [], 'omitnan')-0.1, 1, 100), z_fit_xz, ...
      'Color', [0.4, 0.4, 0.6], 'LineWidth', 1.5, 'LineStyle', '-'); % Darker soft blue

% Make the line appear more transparent
set(findobj(gca, 'Type', 'line', 'Color', [0.4, 0.4, 0.6]), 'Color', [0.4, 0.4, 0.6, 0.5]);

% Projection onto the YZ Plane
x_proj = min(Var1_brady) * ones(size(Var2_acc)); % Set x to the minimum value of Var1
scatter3(x_proj-0.1, Var2_acc, Var3_beta, 30, 'filled', 'MarkerFaceColor', [0.8, 0.6, 0.8], 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.3); % Soft purple

% Fit regression line for YZ projection
p_yz = polyfit(Var2_acc, Var3_beta, 1); % 1st degree polynomial (linear)
z_fit_yz = polyval(p_yz, linspace(min(Var2_acc), max(Var2_acc), 100));
plot3(repmat(min(Var1_brady, [], 'omitnan')-1, 1, 100), linspace(min(Var2_acc), max(Var2_acc), 100), z_fit_yz, ...
      'Color', [0.6, 0.4, 0.6], 'LineWidth', 1.5, 'LineStyle', '-'); % Darker soft purple

% Make the line appear more transparent
set(findobj(gca, 'Type', 'line', 'Color', [0.6, 0.4, 0.6]), 'Color', [0.6, 0.4, 0.6, 0.5]);

% Adjust the axis limits for additional space
xlim([min(Var1_brady) - 1, max(Var1_brady) + 1]); % Additional space for X-axis
ylim([min(Var2_acc) - 0.1, max(Var2_acc) + 0.1]); % Additional space for Y-axis
zlim([min(Var3_beta) - 0.1, max(Var3_beta) + 0.1]); % Additional space for Z-axis

% Enable the box and set thicker lines
box on;
ax = gca; % Get current axes
ax.XColor = 'k'; % Set color for X-axis
ax.YColor = 'k'; % Set color for Y-axis
ax.ZColor = 'k'; % Set color for Z-axis

% Increase the thickness of the axis lines
ax.LineWidth = 1.5; % Thicker lines for the axes

% Make the font of the labels and numbers thicker
set(gca, 'FontWeight', 'bold', 'FontSize', 12);

% Adjust the view for better visualization
view(30, 30);
axis vis3d; % Maintain aspect ratio
hold off;
grid off