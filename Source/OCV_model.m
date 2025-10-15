% This Model uses 3 parameters for calibration LAM_anode(Lithiated), LAM_Cathode(Delithiated),
% LLI_pure (plating SEI or both)

%% Initialization
clc
clear
close all

%% Select aged scenario 

aged_file_name='OCV_aged_newbalancing_LAM_cathode_LLI_10Ah.xlsx';

%%  Define Paths

currentpath = pwd();
parentPath = fileparts(currentpath);  
test_files = fullfile(parentPath, "Test_Data");

%% Define constants

Cell_capacity = 63; % 1.14861 Ah

%% Read fresh data
basePath = test_files;
data_OCV_fresh = readtable(fullfile(basePath, "OCV_fresh.xlsx"));
data_OCP_anode = readtable(fullfile(basePath, "OCP_anode_halfcell.xlsx"));
data_OCP_cathode = readtable(fullfile(basePath, "OCP_cathode_halfcell.xlsx"));

SOC_anode_relative = data_OCP_anode.SOC_relative;
capacity_anode = (SOC_anode_relative * Cell_capacity - Cell_capacity(1)) * (-1);
capacity_shifted_anode = capacity_anode - min(capacity_anode);
capacity_anode_fresh=max(capacity_shifted_anode);
additional_capacity=capacity_anode_fresh-Cell_capacity;
OCP_anode = data_OCP_anode.OCP_anode;

SOC_cathode_relative = data_OCP_cathode.SOC_relative;
capacity_cathode = (SOC_cathode_relative * Cell_capacity - Cell_capacity(1)) * (-1);
capacity_shifted_cathode = capacity_cathode - min(capacity_cathode);
capacity_cathode_fresh=max(capacity_shifted_cathode);
OCP_cathode = data_OCP_cathode.OCP_cathode;

SOC_cell_fresh = data_OCV_fresh.SOC_fresh;
OCV_cell_fresh = data_OCV_fresh.OCV_fresh;
capacity_cell_fresh = (SOC_cell_fresh * Cell_capacity - Cell_capacity(1)) * (-1);
capacity_cell_fresh = capacity_cell_fresh - capacity_cell_fresh(1);

% define a common SOC range so that we can substract the 2 curves 
SOC_min_common = max(min(SOC_anode_relative), min(SOC_cathode_relative));
SOC_max_common = min(max(SOC_anode_relative), max(SOC_cathode_relative));
SOC_common = linspace(SOC_min_common, SOC_max_common, 10000);

% Interpolate the voltages to the common SOC range
OCP_anode_transformed = interp1(SOC_anode_relative, OCP_anode, SOC_common, 'linear', NaN);
OCP_cathode_transformed = interp1(SOC_cathode_relative,OCP_cathode, SOC_common, 'linear', NaN);

% Calculate the fresh cell OCV
OCV_fresh_calculated=OCP_cathode_transformed-OCP_anode_transformed;

%% Loop over aged OCV files
aged_files = {aged_file_name};
cycle_numbers = 1;

LLI_all = [];
LAM_anode_all = [];
LAM_cathode_all = [];
capacity_loss_all = [];
rmse_all = [];

aa_all = [];
ac_all = [];
va_all = [];

OCV_aged = cell(1, length(aged_files));
capacity_aged = cell(1, length(aged_files));
capacity_cell_common_neww = cell(1, length(aged_files));
OCV_neww = cell(1, length(aged_files));
ICA_exp_all = cell(1, length(aged_files));
ICA_fit_all = cell(1, length(aged_files));

ref_capacity_anode = capacity_anode;
ref_capacity_cathode = capacity_cathode;
ref_OCP_anode = OCP_anode;
ref_OCP_cathode = OCP_cathode;

for i = 1:length(aged_files)
    data_aged = readtable(fullfile(basePath, aged_files{i}));
    SOC_aged = data_aged.SOC_aged;
    OCV_aged{i} = data_aged.OCV_aged;

    capacity_aged{i} = (SOC_aged * Cell_capacity - Cell_capacity(1)) * (-1);
    capacity_aged{i} = capacity_aged{i} - capacity_aged{i}(1);

    % set up initial guess and bounds

    initial_guess = [1, 1, 1];
    lb = [0,0,0];
    ub = [1,1,50];

    % More thorough fmincon settings
    options = optimoptions('fmincon', ...
        'Display','none', ...
        'Algorithm','sqp', ...
        'MaxIterations', 1e4, ...
        'MaxFunctionEvaluations', 1e6, ...
        'OptimalityTolerance',1e-12, ...
        'StepTolerance',1e-12);

    % Create a MultiStart object
    ms = MultiStart('UseParallel', true, ...
        'Display', 'off', ...
        'StartPointsToRun', 'all');

    % Define the problem
    problem = createOptimProblem('fmincon', ...
        'objective', @(params) objective_function(params, OCV_aged{i}, capacity_aged{i}, ...
        ref_capacity_anode, ref_capacity_cathode, ref_OCP_anode, ref_OCP_cathode), ...
        'x0', initial_guess, ...
        'lb', lb, ...
        'ub', ub, ...
        'options', options);

    % Run MultiStart with starting points
    % startPoints = RandomStartPointSet('NumStartPoints', 5000);
    % Number of start points you want
    N = 5000;

    % Number of parameters (dimension)
    nParam = length(lb);

    % Generate an Nx(nParam) matrix of LHS values in [0,1].
    lhsMatrix = lhsdesign(N, nParam);

    % Scale the LHS samples to [lb, ub]
    startPointsArray = bsxfun(@plus, ...
        lb, ...
        bsxfun(@times, lhsMatrix, (ub - lb)));

    % Create a custom start point set from these points
    lhsStartPoints = CustomStartPointSet(startPointsArray);

    [popt, fval] = run(ms, problem, lhsStartPoints);

    anode_scaling = popt(1); cathode_scaling = popt(2); LLI_value_anode = popt(3);

    aa_all(end+1) = anode_scaling;
    ac_all(end+1) = cathode_scaling;
    va_all(end+1) = LLI_value_anode;
    
    [rmse, capacity_anode_new, capacity_cathode_new, capacity_cell_common_new, OCV_new ,OCV_new_interp,rmse_V, capacity_trimmed_model,OCV_trimmed_model] = ...
        objective_function(popt, OCV_aged{i}, capacity_aged{i}, ...
        ref_capacity_anode, ref_capacity_cathode, ref_OCP_anode, ref_OCP_cathode);

    % Degradation metrics
    offset_anode_ref = -min(ref_capacity_anode);
    offset_anode_new = -min(capacity_anode_new);
    diff_anode = (ref_capacity_anode(end) + offset_anode_ref) - (capacity_anode_new(end) + offset_anode_new);

    offset_cathode_ref = -min(ref_capacity_cathode);
    offset_cathode_new = -min(capacity_cathode_new);
    diff_cathode = (ref_capacity_cathode(end) + offset_cathode_ref) - (capacity_cathode_new(end) + offset_cathode_new);

    LAM_anode_all(i) = diff_anode;
    LAM_cathode_all(i) = diff_cathode;
    LLI_all(i) = LLI_value_anode;
    rmse_all(i) = rmse;

    capacity_cell_common_neww{i} = capacity_cell_common_new;
    OCV_neww{i} = OCV_new;

    [ICA_V_exp, ICA_exp] = computeICA(OCV_aged{i}, capacity_aged{i});
    [ICA_V_fit, ICA_fit] = computeICA(OCV_new, capacity_cell_common_new);

    ICA_exp_all{i} = {ICA_V_exp, ICA_exp};
    ICA_fit_all{i} = {ICA_V_fit, ICA_fit};

    figure;
    hold on;
    plot(ICA_V_exp, ICA_exp, 'k', 'LineWidth', 2);
    plot(ICA_V_fit, ICA_fit, 'r', 'LineWidth', 2);
    xlabel('Voltage [V]'); ylabel('dQ/dV [Ah/V]');
    title(sprintf('ICA Curve - Cycle %d', cycle_numbers(i)));
    legend('Experimental ICA', 'Fitted ICA');
    grid on;
end

cum_LAM_anode = cumsum(LAM_anode_all);
cum_LAM_cathode = cumsum(LAM_cathode_all);
cum_LLI = cumsum(LLI_all);

%% Visualization (as previously included, plus new RMSE and fade plots)

figure;
plot(cycle_numbers, 1000*rmse_V, '-o');
xlabel('Cycle Number'); ylabel('Fit RMSE [mV]');
title('Fitting Error Across Cycles');
grid on;

color_names = {'b', 'c', 'k'};  % Blue, Cyan, Black

figure;
b = bar(cycle_numbers, [LLI_all; LAM_anode_all; LAM_cathode_all]', 'grouped');
legend({'LLI', 'LAM Anode', 'LAM Cathode'}, 'FontSize', 14, 'Location', 'northwest');
xlabel('Cycle Number', 'FontSize', 14);
ylabel('Capacity Loss [Ah]', 'FontSize', 14);
title('Relative Degradation Mechanisms Over Cycles', 'FontSize', 14);
grid on;
for k = 1:length(b)
    b(k).FaceColor = color_names{k};
end

figure;
b = bar(cycle_numbers, [cum_LLI; cum_LAM_anode; cum_LAM_cathode]', 'grouped');
legend({'LLI', 'LAM Anode', 'LAM Cathode'}, 'FontSize', 14, 'Location', 'northwest');
xlabel('Cycle Number', 'FontSize', 14);
ylabel('Cumulative Capacity Loss [Ah]', 'FontSize', 14);
title('Cumulative Degradation Mechanisms', 'FontSize', 14);
grid on;
for k = 1:length(b)
    b(k).FaceColor = color_names{k};
end

figure;
grid on
hold on
plot(capacity_aged{1}, OCV_aged{1}, 'LineWidth', 3);
plot(capacity_trimmed_model,OCV_trimmed_model, '--', 'LineWidth', 3);
xlabel('Cell Capacity', 'FontSize', 14)
ylabel('OCV', 'FontSize', 14)

% figures of electrodes
figure()
plot(capacity_anode,OCP_anode,'LineWidth',3)
hold on
grid on
plot(capacity_anode_new,OCP_anode,'--','LineWidth',3)
xlabel('Relative Cell Capacity [Ah]','FontSize',14)
ylabel('OCP Anode [V]','FontSize',14)
title('Anode Electrode Capacity vs Cell Relative Capacity')

% figures of electrodes
figure()
plot(capacity_cathode,OCP_cathode,'LineWidth',3)
hold on
grid on
plot(capacity_cathode_new,OCP_cathode,'--','LineWidth',3)
xlabel('Relative Cell Capacity [Ah]','FontSize',14)
ylabel('OCP Cathode [V]','FontSize',14)
title('Cathode Electrode capacity vs Cell Relative Capacity')

figure ()
plot(capacity_cell_fresh,OCV_cell_fresh,'LineWidth',3)
hold on
grid on
plot(capacity_anode(2:end-1),OCP_anode(2:end-1),'LineWidth',3)
plot(capacity_cathode(2:end-1),OCP_cathode(2:end-1),'LineWidth',3)
title('Cell Balancing Fresh','FontSize',14)
xlabel('Relative Cell Capacity [Ah]','FontSize',14)
ylabel('OCP/OCV','FontSize',14)
legend('OCV Fresh','Anode OCP','Cathode OCP','Fontsize',14)
xline(0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
xline(Cell_capacity, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');

figure ()
plot(capacity_aged{1},OCV_aged{1},'LineWidth',3)
hold on
grid on
plot(capacity_anode_new(2:end-1),OCP_anode(2:end-1),'LineWidth',3)
plot(capacity_cathode_new(2:end-1),OCP_cathode(2:end-1),'LineWidth',3)
title('Cell Balancing Aged','FontSize',14)
xlabel('Relative Cell Capacity [Ah]','FontSize',14)
ylabel('OCP/OCV','FontSize',14)
legend('OCV Aged','Anode OCP','Cathode OCP','Fontsize',14)
xline(0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
xline(max(capacity_aged{1}), 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');

figure ()
plot(capacity_aged{1},OCV_aged{1},'LineWidth',3)
hold on
grid on
plot(capacity_anode_new(2:end-1),OCP_anode(2:end-1),'--','LineWidth',3)
plot(capacity_anode(2:end-1),OCP_anode(2:end-1),'LineWidth',3)
plot(capacity_cathode_new(2:end-1),OCP_cathode(2:end-1),'--','LineWidth',3)
plot(capacity_cathode(2:end-1),OCP_cathode(2:end-1),'LineWidth',3)
title('Cell Balancing Aged','FontSize',14)
xlabel('Relative Cell Capacity [Ah]','FontSize',14)
ylabel('OCP/OCV','FontSize',14)
legend('OCV Aged','Anode OCP Aged','Anode OCP Fresh','Cathode OCP Aged','Cathode OCP Fresh','Fontsize',14)
xline(0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
xline(max(capacity_aged{1}), 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');

cap_loss_exp=capacity_aged{1}(end);
cap_loss_ocv=capacity_trimmed_model(end);

function [rmse, capacity_anode_new, capacity_cathode_new, capacity_cell_common_new, OCV_new, OCV_new_interp, rmse_V, capacity_model_rel,OCV_trimmed_model] = ...
    objective_function(params, OCV_aged_exp, capacity_cell_aged, capacity_anode, capacity_cathode, OCP_anode, OCP_cathode)

    % Unpack parameters
    aa = params(1); ac = params(2); va = params(3);

    % Apply shift and scale to electrode capacities
    capacity_anode_new = aa * capacity_anode - va;
    capacity_cathode_new = ac * capacity_cathode;

    % Handle collapse cases
    if length(unique(capacity_anode_new)) < 2 || length(unique(capacity_cathode_new)) < 2
        rmse = 1e6; rmse_V = rmse; OCV_new_interp = NaN(size(capacity_cell_aged));
        capacity_cell_common_new = NaN; OCV_new = NaN; return;
    end

    % Determine overlapping capacity region
    capacity_min_common = max(min(capacity_anode_new), min(capacity_cathode_new));
    capacity_max_common = min(max(capacity_anode_new), max(capacity_cathode_new));
    capacity_cell_common_new = linspace(capacity_min_common, capacity_max_common, 10000)';

    % Interpolate OCPs over common capacity axis
    OCP_anode_transformed_new = interp1(unique(capacity_anode_new), OCP_anode, capacity_cell_common_new, 'linear', NaN);
    OCP_cathode_transformed_new = interp1(unique(capacity_cathode_new), OCP_cathode, capacity_cell_common_new, 'linear', NaN);
    OCV_new = OCP_cathode_transformed_new - OCP_anode_transformed_new;

    % Voltage bounds from experimental curve
    voltage_min = min(OCV_aged_exp);
    voltage_max = max(OCV_aged_exp);

    % Filter OCV model within voltage bounds
    valid_voltage_idx = OCV_new >= voltage_min & OCV_new <= voltage_max;
    capacity_trimmed_model = capacity_cell_common_new(valid_voltage_idx);
    OCV_trimmed_model = OCV_new(valid_voltage_idx);

    % Check for degenerate case
    if length(capacity_trimmed_model) < 2
        rmse = 1e6; rmse_V = rmse; OCV_new_interp = NaN(size(capacity_cell_aged)); return;
    end

    % Shift capacity axes to start from 0
    capacity_model_rel = capacity_trimmed_model - min(capacity_trimmed_model);
    capacity_exp_rel = capacity_cell_aged - min(capacity_cell_aged);

    % Interpolate experimental OCV onto model's relative capacity axis
    OCV_aged_interp = interp1(capacity_exp_rel, OCV_aged_exp, capacity_model_rel, 'linear', NaN);

    % Keep only valid points
    valid_idx = ~isnan(OCV_aged_interp);
    OCV_model_valid = OCV_trimmed_model(valid_idx);
    OCV_exp_valid = OCV_aged_interp(valid_idx);

    if length(OCV_model_valid) < 2
        rmse = 1e6; rmse_V = rmse; OCV_new_interp = NaN(size(capacity_cell_aged)); return;
    end

    % Final RMSE
    voltage_diff = OCV_model_valid - OCV_exp_valid;
    rmse_V = sqrt(mean(voltage_diff.^2));
    rmse = rmse_V;

    % Penalize bad overlap
    coverage_ratio = sum(valid_idx) / length(capacity_model_rel);
    if coverage_ratio < 0.9
        rmse = rmse + 100 * (1 - coverage_ratio);
    end

    % Placeholder for compatibility
    OCV_new_interp = NaN(size(capacity_cell_aged));
end

function [V_mid, dQdV] = computeICA(V, Q)
    % Clean input
    valid = ~(isnan(V) | isnan(Q));
    V = V(valid); Q = Q(valid);

    % Sort and remove duplicates
    [V, idx] = sort(V);
    Q = Q(idx);
    [V, ia] = unique(V, 'stable');
    Q = Q(ia);

    % Downsample 
    V = V(1:1:end);
    Q = Q(1:1:end);

    % Smooth voltage before derivative
    if length(V) >= 11
        V_smooth = smoothdata(V, 'sgolay', min(201, length(V) - mod(length(V)+1,2)));
    else
        V_smooth = V;
    end

    % Compute ICA
    dQ = diff(Q);
    dV = diff(V_smooth);
    dQdV_raw = dQ ./ dV;
    V_mid = (V_smooth(1:end-1) + V_smooth(2:end)) / 2;

    % --- NEW: Smooth ICA curve itself ---
    if length(dQdV_raw) >= 11
        dQdV = smoothdata(dQdV_raw, 'sgolay', min(31, length(dQdV_raw) - mod(length(dQdV_raw)+1,2)));
    else
        dQdV = dQdV_raw;
    end
end
