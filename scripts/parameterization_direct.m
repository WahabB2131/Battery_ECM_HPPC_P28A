%% parameterization_direct.m  (HPPC CSV version, LS + 3-RC, with NaN guards)
% Parameterizes a 1st/2nd/3rd order ECM from HPPC time-domain data (CSV).
% Positive current = discharge. Uses least-squares solver (LS) and sanitizes
% seeds/bounds to avoid NaNs or invalid intervals.

clear; clc;

%% Paths
settings.folders.current = cd;
settings.folders.functions = fullfile('..','scripts','functions');
settings.folders.data     = fullfile('..','data');
settings.folders.result   = fullfile('..','results');
addpath(settings.folders.current, settings.folders.functions, ...
        settings.folders.data, settings.folders.result);

if ~exist(settings.folders.result, 'dir'), mkdir(settings.folders.result); end

%% Cell + model settings (Molicel P28A defaults)
settings.cell.name                 = "Molicel_P28A";
settings.cell.Vmax                 = 4.2;
settings.cell.Vmin                 = 2.5;
settings.cell.capacity_Ah_nominal  = 2.8;
settings.cell.capacity_Ah_actual   = 2.8;   % adjust if you know tested capacity

settings.data.deltaT   = 0.1;     % seconds (fallback if not inferable)
settings.optim.method  = "LS";    % <- Least-squares (robust and simple)
settings.ECM_info.order = 3;      % <- Keep 3-RC to match ecm.m indexing

%% Pick HPPC CSV (expects headers: time_s,current_A,voltage_V)
[cf, cp] = uigetfile({'*.csv','CSV Files'}, 'Select HPPC CSV', settings.folders.data);
if isequal(cf,0), error('No CSV selected.'); end
T = readtable(fullfile(cp, cf));

need = {'time_s','current_A','voltage_V'};
if any(~ismember(need, T.Properties.VariableNames))
    error('CSV must have headers: time_s,current_A,voltage_V');
end

%% Build "meas" table the pipeline expects
meas = table();
meas.Time    = T.time_s(:);
meas.Current = T.current_A(:);
meas.Voltage = T.voltage_V(:);

% Basic clean + align
bad = any( isnan([meas.Time,meas.Current,meas.Voltage]) | ...
           isinf([meas.Time,meas.Current,meas.Voltage]), 2);
meas(bad,:) = [];
meas.Time = meas.Time - meas.Time(1);

% Coulomb counting (negative current = discharge)
Q_Ah = settings.cell.capacity_Ah_actual;
Ah = cumtrapz(meas.Time, -meas.Current)/3600;   % discharge increases Ah
meas.Ah  = Ah;
meas.SOC = 1 - Ah / Q_Ah;
meas.SOC = max(0, min(1, meas.SOC));

% Trim after Vmin
ind = find(meas.Voltage <= settings.cell.Vmin, 1);
if ~isempty(ind), meas = meas(1:ind, :); end

% Try to infer deltaT from data (fallback to settings.data.deltaT)
if height(meas) >= 3
    dt_est = median(diff(meas.Time));
    if isfinite(dt_est) && dt_est > 0, settings.data.deltaT = dt_est; end
end

%% Initial parameter grid / breakpoints
% Decreasing SOC breakpoints, dense near 0% and 100% SOC
settings.parameters.SOC_breakpoints = [1:-0.01:0.9, 0.85:-0.05:0.1, 0.09:-0.01:0];
settings.parameters.num_of_breakpoints = length(settings.parameters.SOC_breakpoints);

% Initial guesses + bounds via repo helper
settings.parameters.param = parameter_initialization(settings);
settings.parameters.param.SOC = settings.parameters.SOC_breakpoints;

%% Split HPPC into SOC segments and set OCV seeds (SANITIZED)
segments = condition_and_split_data(settings, meas);

% Robust average (avoid NaNs)
segMeans = cell(size(segments,1),1);
for ii = 1:numel(segMeans)
    v = segments{ii,3}.Voltage;
    v = v(isfinite(v));
    if isempty(v)
        segMeans{ii,1} = (settings.cell.Vmax + settings.cell.Vmin)/2;
    else
        segMeans{ii,1} = mean(v);
    end
end

settings.parameters.param.Em    = [settings.cell.Vmax; cell2mat(segMeans)];
settings.parameters.param.Em    = settings.parameters.param.Em(:).'; % row
settings.parameters.param.EmMin = settings.parameters.param.Em * 0.95;
settings.parameters.param.EmMax = settings.parameters.param.Em * 1.10;

% --- SANITIZE OCV SEEDS (avoid NaNs/Inf)
em  = settings.parameters.param.Em;
emn = settings.parameters.param.EmMin;
emx = settings.parameters.param.EmMax;
bad = ~isfinite(em) | ~isfinite(emn) | ~isfinite(emx);
if any(bad)
    mid = (settings.cell.Vmax + settings.cell.Vmin)/2;
    em(bad)  = mid;
    emn(bad) = settings.cell.Vmin;
    emx(bad) = settings.cell.Vmax;
end
settings.parameters.param.Em    = em;
settings.parameters.param.EmMin = emn;
settings.parameters.param.EmMax = emx;

% Show the segments (quick visual check)
figure('WindowStyle',"docked");
ax(1)=subplot(2,1,1); hold on; title('Current (A)'); grid on;
ax(2)=subplot(2,1,2); hold on; title('Voltage (V)'); grid on;
for i = 1:height(segments)
    plot(ax(1), segments{i,3}.Time,    segments{i,3}.Current);
    plot(ax(2), segments{i,3}.Time,    segments{i,3}.Voltage);
end
linkaxes(ax,'x');

%% Optimize per segment (direct method)
optObj_prev = [];
for i = 1:height(segments)
    % Build the optimization object for segment i
    param = settings.parameters.param;

    if i > 1
        if ~exist('optObj_prev','var') || isempty(optObj_prev)
            warning('Previous optimization states missing; initializing zeros.');
            optObj_prev.endStates = struct('I_RC', zeros(1, settings.ECM_info.order), ...
                                           'SOC', segments{i-1,3}.SOC(end), ...
                                           'Vt',  segments{i-1,3}.Voltage(end));
        end
        optObj_current.SOC   = [param.SOC(i+1)];
        optObj_current.param = [param.Em(i+1); param.R0(i+1); param.Rx(1:end,i+1); param.Tx(1:end,i+1)];
        optObj_current.lb    = [param.EmMin(i+1); param.R0Min(i+1); param.RxMin(1:end,i+1); param.TxMin(1:end,i+1)];
        optObj_current.ub    = [param.EmMax(i+1); param.R0Max(i+1); param.RxMax(1:end,i+1); param.TxMax(1:end,i+1)];
        optObj_current.initStates = optObj_prev.endStates;
    else
        optObj_current.SOC   = [param.SOC(1); param.SOC(2)];
        optObj_current.param = [param.Em(1); param.R0(1); param.Rx(1:end,1); param.Tx(1:end,1); ...
                                param.Em(2); param.R0(2); param.Rx(1:end,2); param.Tx(1:end,2)];
        optObj_current.lb    = [param.EmMin(1); param.R0Min(1); param.RxMin(1:end,1); param.TxMin(1:end,1); ...
                                param.EmMin(2); param.R0Min(2); param.RxMin(1:end,2); param.TxMin(1:end,2)];
        optObj_current.ub    = [param.EmMax(1); param.R0Max(1); param.RxMax(1:end,1); param.TxMax(1:end,1); ...
                                param.EmMax(2); param.R0Max(2); param.RxMax(1:end,2); param.TxMax(1:end,2)];
        optObj_current.initStates.I_RC = zeros(1, settings.ECM_info.order);
        optObj_current.initStates.Vt   = segments{i,3}.Voltage(1);
        optObj_current.initStates.SOC  = segments{i,3}.SOC(1);
        optObj_prev = [];
    end

    % --- SANITIZE BOUNDS / INITIAL GUESS (no NaN/Inf; ensure lb<ub; clamp)
    lb = optObj_current.lb;  ub = optObj_current.ub;  p = optObj_current.param;
    lb(~isfinite(lb)) = 1e-9;
    ub(~isfinite(ub)) = 1.0;
    fix = ub <= lb; ub(fix) = lb(fix) + 1e-6;
    p(~isfinite(p)) = (lb(~isfinite(p)) + ub(~isfinite(p))) / 2;
    p = min(max(p, lb), ub);
    optObj_current.lb = lb; optObj_current.ub = ub; optObj_current.param = p;

    % Segment data & objective
    optObj_current.segment = segments{i,3};
    % --- Skip empty / too-short / invalid segments ---
seg = segments{i,3};
if isempty(seg) || height(seg) < 2 || any(~isfinite(seg.Voltage))
    fprintf('Skipping pulse %d: empty/invalid segment.\n', i);
    continue;
end

    settings.optim.batt_model = @ecm;
    fun = @(param_opt) parameterization_Objective(settings, optObj_current, optObj_prev, param_opt);

    % Optimize
    x = parameterization_Optimize(fun, optObj_current, settings.optim.method);

    % Before/after tables for logging/plotting
    optObj_current.param_before       = optObj_current.param;
    optObj_current.param_before_table = format_opt_param(optObj_current.param_before, settings.ECM_info.order, "vector2table");
    optObj_current.param_before_table.SOC = optObj_current.SOC;

    optObj_current.param_after        = x';
    optObj_current.param_after_table  = format_opt_param(optObj_current.param_after, settings.ECM_info.order, "vector2table");
    optObj_current.param_after_table.SOC = optObj_current.SOC;

    % Simulate before/after
    current_dmd = optObj_current.segment.Current;
    capacity_Ah = settings.cell.capacity_Ah_actual;
    initStates  = optObj_current.initStates;

    param_tbl = format_opt_param(settings.parameters.param, settings.ECM_info.order, "struct2table");
    [Vt_before, ~, ~] = settings.optim.batt_model(settings, current_dmd, initStates, param_tbl, capacity_Ah);

    param_struct = format_opt_param(optObj_current.param_after, settings.ECM_info.order, "vector2struct");
    if i > 1
        [settings.parameters.param.Em(i+1), ...
         settings.parameters.param.R0(i+1), ...
         settings.parameters.param.Rx(1:end,i+1), ...
         settings.parameters.param.Tx(1:end,i+1)] = ...
            deal(param_struct.Em, param_struct.R0, param_struct.Rx', param_struct.Tx');
    else
        [settings.parameters.param.Em(1:2), ...
         settings.parameters.param.R0(1:2), ...
         settings.parameters.param.Rx(1:end,1:2), ...
         settings.parameters.param.Tx(1:end,1:2)] = ...
            deal(param_struct.Em(1:2), param_struct.R0(1:2), param_struct.Rx', param_struct.Tx');
    end

    param_tbl = format_opt_param(settings.parameters.param, settings.ECM_info.order, "struct2table");
    [Vt_after, ~, endStates] = settings.optim.batt_model(settings, current_dmd, initStates, param_tbl, capacity_Ah);

    % Plot measured vs simulated
    figName = "Pulse " + string(i);
    figure('Name', figName, 'WindowStyle','docked'); hold on; grid on;
    plot(optObj_current.segment.Time, optObj_current.segment.Voltage, 'DisplayName','Measured Vt');
    plot(optObj_current.segment.Time, Vt_before,                  'DisplayName','Before Optim');
    plot(optObj_current.segment.Time, Vt_after,                   'DisplayName','After Optim');
    legend('Location','best'); title(sprintf('Sim vs Meas (Pulse %d)', i));

    % RMSE display
    Vt_rmse = sqrt(mean( (optObj_current.segment.Voltage(1:numel(Vt_after)) - Vt_after).^2 ));
    fprintf('Pulse %d RMSE: %.2f mV\n', i, 1000*Vt_rmse);

    % Save rolling results
    optObj_current.endStates = endStates;
    if i ~= height(segments)
        filename = fullfile(settings.folders.result, 'temp', ...
            sprintf('Parameters_direct_HPPC_%dRC_%d.mat', settings.ECM_info.order, i));
        if ~exist(fileparts(filename),'dir'), mkdir(fileparts(filename)); end
    else
        filename = fullfile(settings.folders.result, ...
            sprintf('Parameters_direct_HPPC_%dRC.mat', settings.ECM_info.order));
    end
    save(filename, 'settings', 'optObj_current');

    % carry over
    optObj_prev = optObj_current;
    optObj_current = [];
end

%% Auto-save last figure + params summary
try
    resultsDir = settings.folders.result;
    if ~exist(resultsDir,'dir'), mkdir(resultsDir); end
    figs = findobj('Type','figure');
    if ~isempty(figs), saveas(figs(1), fullfile(resultsDir,'hppc_fit.png')); end

    % Pack a lightweight params summary (end-of-run)
    tbl = format_opt_param(settings.parameters.param, settings.ECM_info.order, "struct2table");
    try, writetable(tbl, fullfile(resultsDir,'ecm_params.csv')); end
catch ME
    warning('Autosave failed: %s', ME.message);
end

%% -------- helper: segmenter --------
function segments = condition_and_split_data(settings, meas)
% Formats input data and divide into segments by SOC

    % accept table or struct
    if istable(meas)
        meas_optim = meas;
    else
        meas_optim = struct2table(meas);
    end

    % delete NaN/Inf rows
    bad = any(isnan([meas_optim.Time,meas_optim.Current,meas_optim.Voltage]) | ...
              isinf([meas_optim.Time,meas_optim.Current,meas_optim.Voltage]), 2);
    meas_optim(bad,:) = [];

    % trim after Vmin
    ind = find(meas_optim.Voltage <= settings.cell.Vmin, 1);
    if ~isempty(ind), meas_optim = meas_optim(1:ind,:); end

    % ensure Ah/SOC exist (build if missing)
    if ~ismember('Ah', meas_optim.Properties.VariableNames)
        Ah = cumtrapz(meas_optim.Time, -meas_optim.Current)/3600;
        meas_optim.Ah = Ah;
    end
    if ~ismember('SOC', meas_optim.Properties.VariableNames)
        Q_Ah = settings.cell.capacity_Ah_actual;
        meas_optim.SOC = 1 - meas_optim.Ah / Q_Ah;
    end
    meas_optim.Time = meas_optim.Time - meas_optim.Time(1);

    % split by decreasing SOC breakpoints
    SOC = settings.parameters.param.SOC;
    validateattributes(SOC, "double", "decreasing");

    segments = cell(length(SOC)-1, 4);
    for i = 1:length(SOC)-1
        i1 = find(meas_optim.SOC <= SOC(i), 1);
        i2 = find(meas_optim.SOC <= SOC(i+1), 1);
        iStart = min(i1, i2);
        iEnd   = min(height(meas_optim.SOC), max(i1, i2) + 100);
        if isempty(iEnd), iEnd = height(meas_optim); end

        segTbl = meas_optim(iStart:iEnd, :);
        v = segTbl.Voltage; v = v(isfinite(v));
        if isempty(v), segMean = (settings.cell.Vmax + settings.cell.Vmin)/2; else, segMean = mean(v); end

        segments{i,1} = [SOC(i), SOC(i+1)];
        segments{i,2} = [iStart, iEnd];
        segments{i,3} = segTbl;
        segments{i,4} = segMean;
    end
end




