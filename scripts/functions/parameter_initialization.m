function parameters_output = parameter_initialization(settings)
% Sets initial guesses & bounds for ECM parameters.
% Always returns a struct for 1/2/3-RC and any cell name.

    % --- required inputs from settings ---
    ECM_order = settings.ECM_info.order;
    num_of_breakpoints = settings.parameters.num_of_breakpoints;
    Vmax = settings.cell.Vmax;
    Vmin = settings.cell.Vmin;

    % ---- helper to fill OCV arrays ----
    function ocv_block()
        parameters_output.Em    = (Vmax+Vmin)/2 * ones(1, num_of_breakpoints);
        parameters_output.EmMin = Vmin * ones(1, num_of_breakpoints);
        parameters_output.EmMax = Vmax * ones(1, num_of_breakpoints);
    end

    % ---- choose initial magnitudes by cell (Ohms / seconds) ----
    % P28A (2.8 Ah) typical: R0 ~ 0.005–0.03 Ω. Start moderate and let bounds be wide.
    switch string(settings.cell.name)
        case "Molicel_P28A"
            R0_guess = 2.0e-2;         % 0.020 Ω
            R_guess  = 1.5e-2;         % 0.015 Ω for each RC branch
            T1_guess = 5;              % 5 s
            T2_guess = 60;             % 1 min
            T3_guess = 800;            % ~13 min

        case "EVE280"
            % Keep author's scale for the big cell if ever used again
            if ECM_order == 1
                R0_guess = 1e-3; R_guess = 1e-3; T1_guess = 1; T2_guess = 50; T3_guess = 1000;
            else
                R0_guess = 1e-4; R_guess = 1e-4; T1_guess = 1; T2_guess = 100; T3_guess = 1000;
            end

        otherwise
            % Generic defaults similar to P28A
            R0_guess = 2.0e-2;
            R_guess  = 1.5e-2;
            T1_guess = 5;
            T2_guess = 60;
            T3_guess = 800;
    end

    % ---- bounds (wide, positive) ----
    R0_min = max(1e-5, 0.25*R0_guess);
    R0_max = 4*R0_guess;

    Rx_min = max(1e-5, 0.25*R_guess);
    Rx_max = 4*R_guess;

    % time constants in seconds
    T1_min = max(0.1, 0.2*T1_guess); T1_max = 5*T1_guess;
    T2_min = max(1.0, 0.2*T2_guess); T2_max = 5*T2_guess;
    T3_min = max(10.0,0.2*T3_guess); T3_max = 5*T3_guess;

    % ---- fill outputs according to ECM order ----
    ocv_block(); % sets Em/EmMin/EmMax for all breakpoints

    % R0
    parameters_output.R0    = R0_guess * ones(1, num_of_breakpoints);
    parameters_output.R0Min = R0_min    * ones(1, num_of_breakpoints);
    parameters_output.R0Max = R0_max    * ones(1, num_of_breakpoints);

    % RC branches
    switch ECM_order
        case 1
            parameters_output.Rx(1, :)    = R_guess * ones(1, num_of_breakpoints);
            parameters_output.RxMin(1, :) = Rx_min  * ones(1, num_of_breakpoints);
            parameters_output.RxMax(1, :) = Rx_max  * ones(1, num_of_breakpoints);

            parameters_output.Tx(1, :)    = T1_guess * ones(1, num_of_breakpoints);
            parameters_output.TxMin(1, :) = T1_min   * ones(1, num_of_breakpoints);
            parameters_output.TxMax(1, :) = T1_max   * ones(1, num_of_breakpoints);

        case 2
            for k = 1:2
                parameters_output.Rx(k, :)    = R_guess * ones(1, num_of_breakpoints);
                parameters_output.RxMin(k, :) = Rx_min  * ones(1, num_of_breakpoints);
                parameters_output.RxMax(k, :) = Rx_max  * ones(1, num_of_breakpoints);
            end

            parameters_output.Tx(1, :)    = T1_guess * ones(1, num_of_breakpoints);
            parameters_output.TxMin(1, :) = T1_min   * ones(1, num_of_breakpoints);
            parameters_output.TxMax(1, :) = T1_max   * ones(1, num_of_breakpoints);

            parameters_output.Tx(2, :)    = T2_guess * ones(1, num_of_breakpoints);
            parameters_output.TxMin(2, :) = T2_min   * ones(1, num_of_breakpoints);
            parameters_output.TxMax(2, :) = T2_max   * ones(1, num_of_breakpoints);

        case 3
            for k = 1:3
                parameters_output.Rx(k, :)    = R_guess * ones(1, num_of_breakpoints);
                parameters_output.RxMin(k, :) = Rx_min  * ones(1, num_of_breakpoints);
                parameters_output.RxMax(k, :) = Rx_max  * ones(1, num_of_breakpoints);
            end

            parameters_output.Tx(1, :)    = T1_guess * ones(1, num_of_breakpoints);
            parameters_output.TxMin(1, :) = T1_min   * ones(1, num_of_breakpoints);
            parameters_output.TxMax(1, :) = T1_max   * ones(1, num_of_breakpoints);

            parameters_output.Tx(2, :)    = T2_guess * ones(1, num_of_breakpoints);
            parameters_output.TxMin(2, :) = T2_min   * ones(1, num_of_breakpoints);
            parameters_output.TxMax(2, :) = T2_max   * ones(1, num_of_breakpoints);

            parameters_output.Tx(3, :)    = T3_guess * ones(1, num_of_breakpoints);
            parameters_output.TxMin(3, :) = T3_min   * ones(1, num_of_breakpoints);
            parameters_output.TxMax(3, :) = T3_max   * ones(1, num_of_breakpoints);

        otherwise
            error('ECM order must be 1, 2, or 3.');
    end
end


