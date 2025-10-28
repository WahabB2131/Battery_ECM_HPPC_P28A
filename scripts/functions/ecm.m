function [Vt_output, SOC, endStates] = ecm(settings, current_dmd, initStates, parameters, capacity_Ah)
% Robust xRC ECM (1–3 RC branches).
% - Skips cleanly if segment is empty
% - Sorts SOC ascending for interp1
% - Handles missing Rx/Tx columns
% - Guards against index-size mismatches

    % --- basics
    Q      = capacity_Ah * 3600;
    dt     = settings.data.deltaT;
    N      = numel(current_dmd);

    % if the segment is empty, return gracefully
    if N == 0
        Vt_output     = zeros(0,1);
        SOC           = zeros(0,1);
        endStates     = initStates;
        if ~isfield(endStates,'I_RC'), endStates.I_RC = []; end
        if ~isfield(endStates,'Vt'),   endStates.Vt   = []; end
        if ~isfield(endStates,'SOC'),  endStates.SOC  = []; end
        return
    end

    % --- SOC via coulomb counting
    SOC_dis = current_dmd * dt / Q;
    SOC = initStates.SOC * ones(N,1) - cumsum(SOC_dis);

    % --- ensure parameters.SOC is ascending for interp1
    [SOCgrid, idx] = sort(parameters.SOC(:), 'ascend');
    P = parameters;
    P.SOC = SOCgrid;

    % reorder all numeric columns the same way
    var_names = string(parameters.Properties.VariableNames);
    for vn = var_names(:).'
        if vn == "SOC", continue; end
        col = parameters.(vn);
        if isnumeric(col) && numel(col) == numel(SOCgrid)
            P.(vn) = col(idx);
        end
    end

    % clamp SOC into grid range
    SOCi = min(max(SOC, P.SOC(1)), P.SOC(end));

    % --- OCV & R0
    OCV = interp1(P.SOC, P.Em, SOCi, 'linear', 'extrap');
    R0  = interp1(P.SOC, P.R0, SOCi, 'linear', 'extrap');

    % --- discover available RC columns (exact names only)
    rxNames = strings(0,1); txNames = strings(0,1);
    if any(var_names=="Rx"),    rxNames(end+1) = "Rx";    end
    if any(var_names=="Tx"),    txNames(end+1) = "Tx";    end
    for k = 1:3
        if any(var_names=="Rx_"+k), rxNames(end+1) = "Rx_"+k; end
        if any(var_names=="Tx_"+k), txNames(end+1) = "Tx_"+k; end
    end
    K = min(numel(rxNames), numel(txNames));    % actual RC branches present (0..3)

    if K == 0
        % pure R0 model if no RC columns
        Vt_output     = OCV - R0.*current_dmd;
        endStates.I_RC = zeros(1,3);
        endStates.Vt   = Vt_output(end);
        endStates.SOC  = SOC(end);
        return
    end

    % --- interpolate R and T for the K branches
    R = zeros(N,K); T = zeros(N,K);
    for k = 1:K
        Rx_vals = P.(rxNames(k));
        Tx_vals = P.(txNames(k));
        Ri = interp1(P.SOC, Rx_vals, SOCi, 'linear', 'extrap');
        Ti = interp1(P.SOC, Tx_vals, SOCi, 'linear', 'extrap');
        Ri(~isfinite(Ri) | Ri < 0) = 0;
        Ti(~isfinite(Ti) | Ti <= 0) = realmax;  % huge tau = effectively off
        R(:,k) = Ri;  T(:,k) = Ti;
    end

    % --- states
    I_RC = zeros(N,K);
    if isfield(initStates,'I_RC') && ~isempty(initStates.I_RC)
        v = initStates.I_RC(:).';
        I_RC(1,1:min(K,numel(v))) = v(1:min(K,numel(v)));
    end

    % --- first sample
    Vn = zeros(N,K);
    Vn(1,1:K) = I_RC(1,1:K) .* R(1,1:K);

    V = zeros(N,3);                 % [Vt, V_R0, V_RC]
    V(1,2) = R0(1)*current_dmd(1);
    V(1,3) = sum(Vn(1,1:K),2);
    V(1,1) = OCV(1) - V(1,2) - V(1,3);

    % --- time stepping
    for i = 2:N
        VR0 = R0(i) * current_dmd(i);
        alpha = exp(-dt ./ T(i,1:K));
        I_RC(i,1:K) = (1 - alpha).*current_dmd(i) + alpha.*I_RC(i-1,1:K);
        Vn(i,1:K)   = I_RC(i,1:K) .* R(i,1:K);
        VRC = sum(Vn(i,1:K),2);
        V(i,1) = OCV(i) - VR0 - VRC;
        V(i,2) = VR0; V(i,3) = VRC;
    end

    % --- outputs
    endStates.I_RC = zeros(1,3); endStates.I_RC(1:K) = I_RC(end,1:K);
    endStates.Vt   = V(end,1);
    endStates.SOC  = SOC(end);

    if any(~isfinite(V(:,1))), error('ECM produced non-finite Vt'); end
    Vt_output = V(:,1);
end





