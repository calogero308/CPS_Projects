%% =========================================================================
%% SECURE STATE ESTIMATION FOR CPS UNDER SPARSE SENSOR ATTACKS
%% Comparative Analysis: O-PGD, O-PAM, AO-PGD, and AO-PAM Algorithms
%% =========================================================================

clear all; close all; clc;

%% SYSTEM INITIALIZATION & PARAMETERS

% Load nominal system matrices and ground truth trajectories
% Expected variables: A (State Matrix), C (Output Matrix), x0 (True Initial State), a (True Attack Vector)
load("data5.mat")

% Structural Dimensions of the Cyber-Physical System
n = 50;              % State space dimension: x(k) in R^n
q = 20;              % Measurement/Sensor dimension: y(k) in R^q
sparsity_level = 4;  % Sparsity bound (||a||_0 <= h): Number of corrupted sensors
k_limit = 250;       % Temporal horizon for the online estimation window

% --- Memory Preallocation for State Estimation Metric: MSE = (||x_est - x_true||^2)/n ---
state_est_error_x_opgd   = zeros(k_limit,1);
state_est_error_x_opam   = zeros(k_limit,1);
state_est_error_x_aopgd  = zeros(k_limit,1);
state_est_error_x_aopam  = zeros(k_limit,1);

% --- Memory Preallocation for Support Detection Metric: ||supp(a_est) \Delta supp(a_true)||_0 ---
support_attack_error_opgd  = zeros(k_limit,1);
support_attack_error_opam  = zeros(k_limit,1);
support_attack_error_aopgd = zeros(k_limit,1);
support_attack_error_aopam = zeros(k_limit,1);

% --- Memory Preallocation for Statistical Misclassification Counters ---
false_positive_opgd  = zeros(k_limit,1);
false_positive_opam  = zeros(k_limit,1);
false_positive_aopgd = zeros(k_limit,1);
false_positive_aopam = zeros(k_limit,1);

false_negative_opgd  = zeros(k_limit,1);
false_negative_opam  = zeros(k_limit,1);
false_negative_aopgd = zeros(k_limit,1);
false_negative_aopam = zeros(k_limit,1);

% Ground truth attack support indicator matrix (Boolean mask)
true_support = (a ~= 0);


%% HYPERPARAMETER CONFIGURATION & SCENARIO AUTOMATION

% =========================================================================
% USER INTERFACE: CHOOSE EXPERIMENTAL SCENARIO TO SIMULATE
% =========================================================================
run_select = 4;  % <--- OPTIONS: [1 = Controlled Failure, 2 = Suboptimal, 3 = Balanced, 4 = Optimal]

% Comprehensive Parameter Grid Archive (Scenarios 1-4)
% Column Mapping: [nu_pgd, lam_pgd, mu_pam, lam_pam, nu_aopgd, lam_aopgd, mu_aopam, lam_aopam]
P = [
    0.8,  2.0,  5.0, 2.0,  1.0, 2.0,  2.0, 2.0;   % Run 1: Severe Regularization Over-shrinkage
    0.4,  1.5,  2.0, 1.0,  0.5, 1.5,  1.0, 1.5;   % Run 2: Suboptimal/Unbalanced Step Size
    0.2,  0.8,  0.5, 0.5,  0.2, 0.8,  0.5, 0.8;   % Run 3: Balanced Baseline Configuration
    0.05, 1.0,  1.0, 0.5,  0.1, 1.0,  1.2, 0.5    % Run 4: Premium Configuration (Dynamic Decay Scheduling)
];

% --- Dynamic Parameter Extraction via Row Vector Slicing ---
nu_pgd       = P(run_select, 1);     lambda_pgd   = P(run_select, 2);   % O-PGD Parameters
mu_pam       = P(run_select, 3);     lambda_pam   = P(run_select, 4);   % O-PAM Parameters
nu_aopgd     = P(run_select, 5);     lambda_aopgd = P(run_select, 6);   % AO-PGD Parameters
mu_aopam     = P(run_select, 7);     lambda_aopam = P(run_select, 8);   % AO-PAM Parameters

% Optimization Epoch Threshold (Scheduled Step-Size Attenuation)
k_soglia     = 100;                           

%% STRUCTURAL VERIFICATION PROVES
% Theoretical validation: Evaluates the system's structural unobservability condition via rank deficiency
fprintf('\n--- Structural System Unobservability Check ---\n');
rank_deficiency = size(A, 1) - rank(A - eye(size(A,1)));
fprintf('Rank Deficiency of matrix (I - A): %d\n', rank_deficiency);

% Runtime Diagnostics Logging
fprintf('============================================================\n');
fprintf('>> [CPS EXECUTION]: Initializing State Observers...\n');
fprintf('>> [ACTIVE SCENARIO]: Automatically executing Run %d Profile\n', run_select);
fprintf('============================================================\n');


%% ONLINE PROXIMAL GRADIENT DESCENT (O-PGD)

% Cold-start initialization using standard Gaussian distribution
x_new = randn(n,1);
a_new = randn(q,1);

for k = 1:k_limit 

    % Step-size decay schedule to ensure asymptotic convergence near the optimum
    if k > 1 && mod(k, k_soglia) == 0
        nu_pgd = nu_pgd * 0.5; 
    end

    % Observation generation: Nominal state evolution map combined with constant sparse attack
    y_k = C * (A^k) * x0 + a;

    % Store preceding estimates for primal-dual descent steps
    x_old = x_new;
    a_old = a_new;

    % --- Primal Update: Gradient descent on the quadratic loss function w.r.t State (x) ---
    gradient_x = (C * (A^k))' * ((C * (A^k)) * x_old + a_old - y_k);
    x_new      = x_old - nu_pgd * gradient_x;

    % --- Dual Update: Proximal mapping (Soft-Thresholding) w.r.t Attack Vector (a) ---
    gradient_a = (C * (A^k)) * x_old + a_old - y_k; 
    S_app_val  = a_old - nu_pgd * gradient_a;
    
    % L1-norm Sparsity projection
    a_new = sign(S_app_val) .* max(0, abs(S_app_val) - nu_pgd * lambda_pgd);

    % --- Metric Evaluation Profile ---
    state_est_error_x_opgd(k)  = ((norm((A^k) * x_new - (A^k) * x0)^2)) / n;
    est_supp_opgd              = (a_new ~= 0);
    support_attack_error_opgd(k) = sum(abs(est_supp_opgd - true_support));
    false_positive_opgd(k)     = sum(max(0, (est_supp_opgd - true_support)));
    false_negative_opgd(k)     = -sum(min(0, (est_supp_opgd - true_support)));
end


%% ONLINE PROXIMAL ALTERNATING MINIMIZATION (O-PAM)

x_new = randn(n,1);
a_new = randn(q,1);

for k = 1:k_limit

    if k > 200 && mod(k, k_soglia) == 0
        mu_pam = mu_pam * 0.5; 
    end

    x_old = x_new;
    a_old = a_new;

    y_k = C * (A^k) * x0 + a;

    % --- Primal Subproblem: Exact Quadratic Minimization via Ridge Regression / Tikhonov Regularization ---
    first_term_x_new  = ((C * (A^k))' * (C * (A^k)) + mu_pam * eye(n)) \ eye(n);
    second_term_x_new = (mu_pam * x_old + (C * (A^k))' * (y_k - a_old));
    x_new             = first_term_x_new * second_term_x_new;
    
    % --- Dual Subproblem: Proximal operator isolation under frozen Primal state ---
    S_app_val = y_k - (C * (A^k)) * x_new + mu_pam * a_old;
    a_new     = (1 / (1 + mu_pam)) * sign(S_app_val) .* max(0, abs(S_app_val) - lambda_pam);
     
    % --- Metric Evaluation Profile ---
    state_est_error_x_opam(k)  = ((norm((A^k) * x_new - (A^k) * x0)^2)) / n;
    est_supp_opam              = (a_new ~= 0);
    support_attack_error_opam(k) = sum(abs(est_supp_opam - true_support));
    false_positive_opam(k)     = sum(max(0, (est_supp_opam - true_support)));
    false_negative_opam(k)     = -sum(min(0, (est_supp_opam - true_support)));
end


%% AGGREGATED ONLINE PROXIMAL GRADIENT DESCENT (AO-PGD)

x_new = randn(n,1);
a_new = randn(q,1);

for k = 1:k_limit 

    if k > 1 && mod(k, k_soglia) == 0
        nu_aopgd = nu_aopgd * 0.5; 
    end

    x_old = x_new;
    a_old = a_new;

    % --- Empirical Risk Minimization: Cumulative Gradient Accumulation across Historical Horizon ---
    gradient_x_sum = zeros(n,1);
    for j = 1:k
        y_j            = C * (A^j) * x0 + a;
        gradient_x_sum = gradient_x_sum + (C * (A^j))' * ((C * (A^j)) * x_old + a_old - y_j);
    end
   
    % Primal state update normalized over historical window cardinality
    x_new = x_old - nu_aopgd * (1 / (k + 1)) * gradient_x_sum;

    % --- Dual Aggregated Update: Accumulation of Sparsity Gradients ---
    gradient_a_sum = zeros(q,1);
    for j = 1:k
        y_j            = C * (A^j) * x0 + a;
        gradient_a_sum = gradient_a_sum + (C * (A^j)) * x_old + a_old - y_j; 
    end
    
    S_app_val = a_old - nu_aopgd * (1 / (k + 1)) * gradient_a_sum;
    a_new     = sign(S_app_val) .* max(0, abs(S_app_val) - nu_aopgd * lambda_aopgd);

    % --- Metric Evaluation Profile ---
    state_est_error_x_aopgd(k)  = ((norm((A^k) * x_new - (A^k) * x0)^2)) / n;
    est_supp_aopgd              = (a_new ~= 0);
    support_attack_error_aopgd(k) = sum(abs(est_supp_aopgd - true_support));
    false_positive_aopgd(k)     = sum(max(0, (est_supp_aopgd - true_support)));
    false_negative_aopgd(k)     = -sum(min(0, (est_supp_aopgd - true_support)));
end


%% AGGREGATED ONLINE PROXIMAL ALTERNATING MINIMIZATION (AO-PAM)

x_new = randn(n,1);
a_new = randn(q,1);

for k = 1:k_limit 

    % High-iteration damping to filter out high-frequency estimation noise
    if k > 200 && mod(k, k_soglia) == 0
        mu_aopam = mu_aopam * 0.5; 
    end

    x_old = x_new;
    a_old = a_new;

    % --- Aggregated Least-Squares Configuration: Batch Hessian and Gradient Tracking ---
    sum_hessian_x = zeros(n,n);
    sum_grad_x    = zeros(n,1);

    for j = 1:k
        y_j           = C * (A^j) * x0 + a;
        sum_hessian_x = sum_hessian_x + (C * (A^j))' * (C * (A^j));
        sum_grad_x    = sum_grad_x + (C * (A^j))' * (y_j - a_old);
    end

    % Time-averaged matrix inversion subproblem
    first_term_x_new  = ((1 / k) * sum_hessian_x + mu_aopam * eye(n)) \ eye(n);
    second_term_x_new = (1 / k) * sum_grad_x + mu_aopam * x_old;
    x_new             = first_term_x_new * second_term_x_new;
    
    % --- Aggregated Dual Subproblem: Cumulative Innovation Error Processing ---
    sum_err_a = zeros(q,1);
    for j = 1:k
        y_j       = C * (A^j) * x0 + a;
        sum_err_a = sum_err_a + (y_j - C * (A^j) * x_new); 
    end
        
    S_app_val = ((1 / k) * sum_err_a + mu_aopam * a_old) / (1 + mu_aopam);
    a_new     = sign(S_app_val) .* max(0, abs(S_app_val) - lambda_aopam / (1 + mu_aopam));
     
    % --- Metric Evaluation Profile ---
    state_est_error_x_aopam(k)  = ((norm((A^k) * x_new - (A^k) * x0)^2)) / n;
    est_supp_aopam              = (a_new ~= 0);
    support_attack_error_aopam(k) = sum(abs(est_supp_aopam - true_support));
    false_positive_aopam(k)     = sum(max(0, (est_supp_aopam - true_support)));
    false_negative_aopam(k)     = -sum(min(0, (est_supp_aopam - true_support)));
end


%% DASHBOARD DISPLAY: CUMULATIVE SUBPLOTS FOR REAL-TIME ANALYSIS

figure(1);

% State Tracking Error Axis (Logarithmic Map)
subplot(2, 2, 1);
semilogy(1:k_limit, state_est_error_x_opgd,  'g', 'LineWidth', 1.5); hold on;
semilogy(1:k_limit, state_est_error_x_opam,  'r', 'LineWidth', 1.5);
semilogy(1:k_limit, state_est_error_x_aopgd, 'b', 'LineWidth', 1.5);
semilogy(1:k_limit, state_est_error_x_aopam, 'm', 'LineWidth', 1.5); hold off;
title('State Estimation Error'); xlabel('Time step (k)'); ylabel('Error (Log Scale)');
grid on; legend('O-PGD', 'O-PAM', 'AO-PGD', 'AO-PAM');

% Identification Cardinality Discrepancy Axis
subplot(2, 2, 2);
plot(1:k_limit, support_attack_error_opgd,  'g', 'LineWidth', 1.5); hold on;
plot(1:k_limit, support_attack_error_opam,  'r', 'LineWidth', 1.5);
plot(1:k_limit, support_attack_error_aopgd, 'b', 'LineWidth', 1.5);
plot(1:k_limit, support_attack_error_aopam, 'm', 'LineWidth', 1.5); hold off;
title('Support Attack Error'); xlabel('Time step (k)'); ylabel('Active Channel Misalignment');
grid on; legend('O-PGD', 'O-PAM', 'AO-PGD', 'AO-PAM');

% False Positive Rate Axis
subplot(2, 2, 3);
plot(1:k_limit, false_positive_opgd,  'g', 'LineWidth', 1.5); hold on;
plot(1:k_limit, false_positive_opam,  'r', 'LineWidth', 1.5);
plot(1:k_limit, false_positive_aopgd, 'b', 'LineWidth', 1.5);
plot(1:k_limit, false_positive_aopam, 'm', 'LineWidth', 1.5); hold off;
title('False Positive'); xlabel('Time step (k)'); ylabel('Count');
grid on; legend('O-PGD', 'O-PAM', 'AO-PGD', 'AO-PAM');

% False Negative Rate Axis
subplot(2, 2, 4);
plot(1:k_limit, false_negative_opgd,  'g', 'LineWidth', 1.5); hold on;
plot(1:k_limit, false_negative_opam,  'r', 'LineWidth', 1.5);
plot(1:k_limit, false_negative_aopgd, 'b', 'LineWidth', 1.5);
plot(1:k_limit, false_negative_aopam, 'm', 'LineWidth', 1.5); hold off;
title('False Negative'); xlabel('Time step (k)'); ylabel('Count');
grid on; legend('O-PGD', 'O-PAM', 'AO-PGD', 'AO-PAM');


%% EXPORT GRAPHICS SECTION (HIGH RESOLUTION FOR IEEE PAPER LAYOUT)

% High-contrast scientific palette selection (IEEE Standards compliant)
new_colors = [0.00, 0.45, 0.74;   % Deep Blue
              0.93, 0.69, 0.13;   % Dark Amber/Gold
              0.20, 0.63, 0.17;   % Emerald Green
              0.85, 0.33, 0.10];  % Crimson Red

ls = '-'; 
axis_color = [0.15 0.15 0.15]; 

data_names = {'State Estimation Error', 'Support Attack Error', 'False Positive', 'False Negative'};
file_names = {'State_Err', 'Supp_Err', 'False_Pos', 'False_Neg'};

plot_data = {
    [state_est_error_x_opgd,   state_est_error_x_opam,   state_est_error_x_aopgd,   state_est_error_x_aopam], ...
    [support_attack_error_opgd,  support_attack_error_opam,  support_attack_error_aopgd,  support_attack_error_aopam], ...
    [false_positive_opgd,       false_positive_opam,       false_positive_aopgd,       false_positive_aopam], ...
    [false_negative_opgd,       false_negative_opam,       false_negative_aopgd,       false_negative_aopam]
};

% Standardized loop for rendering standalone high-DPI publication vector graphics
for i = 1:4
    fig_handle = figure('Name', data_names{i}, 'Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 750, 480]);
    current_data = plot_data{i};
    
    for j = 1:4
        if i == 1 
            semilogy(1:k_limit, current_data(:,j), 'Color', new_colors(j,:), 'LineStyle', ls, 'LineWidth', 2);
        else
            plot(1:k_limit, current_data(:,j), 'Color', new_colors(j,:), 'LineStyle', ls, 'LineWidth', 2);
        end
        hold on;
    end
    
    % Figure Customization & Micro-typography rules
    title(data_names{i}, 'Color', axis_color, 'FontSize', 13, 'FontWeight', 'bold', 'FontName', 'Helvetica');
    xlabel('Time step (k)', 'Color', axis_color, 'FontSize', 11, 'FontName', 'Helvetica');
    ylabel('Metric Amplitude', 'Color', axis_color, 'FontSize', 11, 'FontName', 'Helvetica');
    legend('O-PGD', 'O-PAM', 'AO-PGD', 'AO-PAM', 'Location', 'best');
    grid on;
    
    set(gca, 'Color', 'w', 'XColor', axis_color, 'YColor', axis_color, 'FontSize', 10, 'LineWidth', 1.1, 'Box', 'on', 'TickDir', 'in');
    
    % DPI 300 Exportation for seamless integration into LaTeX templates
    exportgraphics(fig_handle, [file_names{i} '.png'], 'Resolution', 300);
end
