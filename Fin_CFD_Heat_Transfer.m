clc; clear all; close all;
%% Problem Setup
L = 0.1; t = 0.002; w = 0.5;
A = t * w; P = 2 * (t + w);
% Define temperatures in Kelvin (250°C -> 523.15 K and 25°C -> 298.15 K)
T_b = 250 + 273.15; 
T_inf = 25 + 273.15;
h = 25; he = 10;
materials = {
    'Aluminum', 237;
    'Stainless Steel', 17;
    'Glass', 0.8
};

tol_theta = 1e-3;  % Tolerance for tip dimensionless temperature
tol_q     = 1e-3;  % Tolerance for heat loss
initN   = 50;      % Starting grid points
deltaN  = 50;      % Grid increment step
maxN    = 5000;    % Maximum grid points to avoid infinite loop

num_materials = size(materials,1);
finalData = cell(num_materials,1);
finalTable = cell(num_materials, 7); % Columns: Material, theta_tip (Ana), theta_tip (Num), Tip Error (%), q (Ana), q (Num), q Error (%)

%% Grid Independence & Final Solution for Each Material
for i = 1:num_materials
    name = materials{i,1}; 
    k = materials{i,2};
    
    % Storage for grid independence results
    gridNs = [];
    theta_tip_array = [];
    q_array = [];
    
    N = initN;
    converged = false;
    prev_theta_tip = NaN;
    prev_q = NaN;
    
    while ~converged && N <= maxN
        dx = L / (N - 1);
        x = linspace(0, L, N);
        m_sq = h * P / (k * A);
        m = sqrt(m_sq);
        mL = m * L;
        B = he / (m * k);
        beta = he * dx / k;
        
        % --- Numerical Solution via Thomas Algorithm ---
        a = ones(1, N); 
        c = ones(1, N); 
        d = zeros(1, N);
        b = -(2 + m_sq * dx^2) * ones(1, N);
        % Base condition (Dirichlet)
        b(1) = 1; c(1) = 0; d(1) = T_b - T_inf;
        % Tip condition (Robin)
        a(N) = 1; b(N) = -(1 + beta); c(N) = 0; d(N) = 0;
        
        % Forward elimination:
        for j = 2:N
            factor = a(j) / b(j-1);
            b(j) = b(j) - factor * c(j-1);
            d(j) = d(j) - factor * d(j-1);
        end
        % Backward substitution:
        theta = zeros(1, N);
        theta(N) = d(N) / b(N);
        for j = N-1:-1:1
            theta(j) = (d(j) - c(j)*theta(j+1)) / b(j);
        end
        theta_nd = theta / (T_b - T_inf);  % Dimensionless temperature
        current_theta_tip = theta_nd(end);
        
        % Convert to dimensional temperature:
        T_num = theta + T_inf;
        % Compute numerical heat loss at the base (finite-difference derivative)
        dT_dx = (-3*T_num(1) + 4*T_num(2) - T_num(3)) / (2*dx);
        current_q = -k * A * dT_dx;
        
        % Store grid data
        gridNs(end+1) = N;
        theta_tip_array(end+1) = current_theta_tip;
        q_array(end+1) = current_q;
        
        % Check convergence (skip first iteration)
        if N > initN
            if abs(current_theta_tip - prev_theta_tip) < tol_theta && abs(current_q - prev_q) < tol_q
                converged = true;
                optN = N;
                break;
            end
        end
        prev_theta_tip = current_theta_tip;
        prev_q = current_q;
        N = N + deltaN;  % Increase grid resolution
    end
    
    if ~converged
        optN = N;
        fprintf('WARNING: Convergence not reached for %s at N = %d\n', name, optN);
    else
        fprintf('Material: %s, Optimal Grid Size: %d\n', name, optN);
    end
    
    % Print grid independence table for this material
    fprintf('\n========== GRID INDEPENDENCE: %s ==========\n', name);
    fprintf('%-10s %-20s %-20s\n', 'N', 'Theta_tip', 'Heat Loss (W)');
    fprintf('----------------------------------------------------------\n');
    for idx = 1:length(gridNs)
        fprintf('%-10d %-20.2f %-20.2f\n', gridNs(idx), theta_tip_array(idx), q_array(idx));
    end
    
    %% Plot Grid Independence Study for current material
    figure;
    subplot(2,1,1);
    plot(gridNs, theta_tip_array, '-o', 'LineWidth',2, 'MarkerSize',8);
    xlabel('Grid Points (N)', 'FontSize',12, 'FontWeight','bold');
    ylabel('Dimensionless Tip Temperature', 'FontSize',12, 'FontWeight','bold');
    title(['Grid Independence: ' name ' - Tip Temperature'], 'FontSize',14, 'FontWeight','bold');
    grid on; box on; set(gca, 'FontSize', 12);
    
    subplot(2,1,2);
    plot(gridNs, q_array, '-o', 'LineWidth',2, 'MarkerSize',8);
    xlabel('Grid Points (N)', 'FontSize',12, 'FontWeight','bold');
    ylabel('Heat Loss (W)', 'FontSize',12, 'FontWeight','bold');
    title(['Grid Independence: ' name ' - Heat Loss'], 'FontSize',14, 'FontWeight','bold');
    grid on; box on; set(gca, 'FontSize', 12);
    
    % Recompute final solutions using optimal grid size:
    N = optN;
    dx = L / (N - 1);
    x = linspace(0, L, N);
    m_sq = h * P / (k * A);
    m = sqrt(m_sq);
    mL = m * L;
    B = he / (m * k);
    beta = he * dx / k;
    
    % --- Analytical Solution (Dimensionless and then Dimensional) ---
    theta_ana = (cosh(m*(L - x)) + B * sinh(m*(L - x))) ./ (cosh(mL) + B * sinh(mL));
    T_ana = T_inf + (T_b - T_inf) * theta_ana;
    theta_tip_ana = theta_ana(end);
    
    % Compute analytical heat loss (from fin analysis):
    q_ana = m * k * A * (T_b - T_inf) * ((B + tanh(mL)) / (1 + B * tanh(mL)));
    
    % --- Numerical Solution (Final Recompute) ---
    a = ones(1, N); 
    c = ones(1, N); 
    d = zeros(1, N);
    b = -(2 + m_sq * dx^2) * ones(1, N);
    b(1) = 1; c(1) = 0; d(1) = T_b - T_inf;
    a(N) = 1; b(N) = -(1 + beta); c(N) = 0; d(N) = 0;
    for j = 2:N
        factor = a(j) / b(j-1);
        b(j) = b(j) - factor * c(j-1);
        d(j) = d(j) - factor * d(j-1);
    end
    theta_final = zeros(1, N);
    theta_final(N) = d(N) / b(N);
    for j = N-1:-1:1
         theta_final(j) = (d(j) - c(j)*theta_final(j+1)) / b(j);
    end
    theta_nd_final = theta_final / (T_b - T_inf);
    T_num_final = theta_final + T_inf;
    dT_dx_final = (-3*T_num_final(1) + 4*T_num_final(2) - T_num_final(3)) / (2*dx);
    q_num_final = -k * A * dT_dx_final;
    theta_tip_num = theta_nd_final(end);
    
    % Compute error percentages:
    tip_err = abs(theta_tip_num - theta_tip_ana) / abs(theta_tip_ana) * 100;
    q_err = abs(q_num_final - q_ana) / abs(q_ana) * 100;
    
    % Save final data for plotting and final tables:
    finalData{i} = struct('name', name, 'x', x, 'T_ana', T_ana, 'T_num', T_num_final, ...
        'theta_ana', theta_ana, 'theta_num', theta_nd_final, 'q_ana', q_ana, 'q_num', q_num_final, 'N', optN);
    
    finalTable{i,1} = name;
    finalTable{i,2} = theta_tip_ana;
    finalTable{i,3} = theta_tip_num;
    finalTable{i,4} = tip_err;
    finalTable{i,5} = q_ana;
    finalTable{i,6} = q_num_final;
    finalTable{i,7} = q_err;
end

%% Print Final Results Tables
% Table for Dimensionless Tip Temperature:
fprintf('\n========== TABLE: Dimensionless Tip Temperature \\Theta_{tip} ==========\n');
fprintf('%-20s %-25s %-25s %-15s\n', 'Material', 'Theta_tip (Analytical)', 'Theta_tip (Numerical)', 'Error (%)');
fprintf('-------------------------------------------------------------------------------\n');
for i = 1:num_materials
    fprintf('%-20s %-25.2f %-25.2f %-15.2f\n', finalTable{i,1}, finalTable{i,2}, finalTable{i,3}, finalTable{i,4});
end

% Table for Heat Loss:
fprintf('\n========== TABLE: Heat Loss (W) ==========\n');
fprintf('%-20s %-25s %-25s %-15s\n', 'Material', 'Heat Loss (Analytical)', 'Heat Loss (Numerical)', 'Error (%)');
fprintf('-------------------------------------------------------------------------------\n');
for i = 1:num_materials
    fprintf('%-20s %-25.2f %-25.2f %-15.2f\n', finalTable{i,1}, finalTable{i,5}, finalTable{i,6}, finalTable{i,7});
end

%% Plotting Final Results with Distinct Line Styles and Colours
% Define distinct colours from two colormaps
colorsAna = winter(num_materials);  % For analytical curves (lines only)
colorsNum = autumn(num_materials);  % For numerical curves (with markers)

% Plot Dimensional Temperature Distribution (Analytical vs Numerical)
figure; hold on;
for i = 1:num_materials
    data = finalData{i};
    % Analytical curve: no marker, dashed line, distinct colour
    plot(data.x, data.T_ana, '--', 'Color', colorsAna(i,:), 'LineWidth', 2, ...
        'DisplayName', [data.name ' (Ana)']);
    % Numerical curve: with hollow circle markers, solid line, distinct colour
    plot(data.x, data.T_num, 'o-', 'Color', colorsNum(i,:), 'LineWidth', 2, ...
        'MarkerSize', 8, 'MarkerFaceColor', 'none', 'DisplayName', [data.name ' (Num)']);
end
xlabel('x (m)', 'FontSize',12, 'FontWeight','bold');
ylabel('Temperature (K)', 'FontSize',12, 'FontWeight','bold');
title('Dimensional Temperature Distribution', 'FontSize',14, 'FontWeight','bold');
legend('Location', 'best', 'FontSize',12);
grid on; box on; set(gca, 'FontSize', 12);

% Plot Dimensionless Temperature Profiles (Analytical vs Numerical)
figure; hold on;
for i = 1:num_materials
    data = finalData{i};
    % Analytical curve: no marker, dash-dot line, distinct colour
    plot(data.x/L, data.theta_ana, '-.', 'Color', colorsAna(i,:), 'LineWidth', 2, ...
        'DisplayName', [data.name ' (Ana)']);
    % Numerical curve: with hollow circle markers, solid line, distinct colour
    plot(data.x/L, data.theta_num, 'o-', 'Color', colorsNum(i,:), 'LineWidth', 2, ...
        'MarkerSize', 8, 'MarkerFaceColor', 'none', 'DisplayName', [data.name ' (Num)']);
end
xlabel('x/L', 'FontSize',12, 'FontWeight','bold');
ylabel('Dimensionless Temperature \Theta', 'FontSize',12, 'FontWeight','bold');
title('Dimensionless Temperature: Analytical vs Numerical', 'FontSize',14, 'FontWeight','bold');
legend('Location', 'best', 'FontSize',12);
grid on; box on; set(gca, 'FontSize', 12);

%% Print Temperature Distribution for Each Material
for i = 1:num_materials
    data = finalData{i};
    fprintf('\n========== Temperature Distribution for %s ==========\n', data.name);
    fprintf('%-10s %-10s\n', 'x (m)', 'T (K)');
    % If the grid has more than 10 points, print first 10 and last point
    if length(data.x) > 10
        for j = 1:10
            fprintf('%-10.2f %-10.2f\n', data.x(j), data.T_num(j));
        end
        fprintf('... (Total points: %d)\n', length(data.x));
        fprintf('%-10.2f %-10.2f\n', data.x(end), data.T_num(end));
    else
        for j = 1:length(data.x)
            fprintf('%-10.2f %-10.2f\n', data.x(j), data.T_num(j));
        end
    end
end
