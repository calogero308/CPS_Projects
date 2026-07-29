clc; clear all; close all;

%% =========================================================================
%  FORMAZIONE MULTIAGENTE — SIMULATORE PRINCIPALE (v2, allineato al paper)
%
%  Tre robot non lineari (R1 leader, R2 e R3 follower) vengono controllati
%  in formazione triangolare su un percorso circolare di riferimento.
%
%  Rispetto alla v1, questa versione:
%    - non permette piu' di scegliere il grafo indipendentemente dalla
%      strategia: il grafo e' imposto automaticamente in base alla
%      strategia scelta, come nel paper (Section III/IV);
%    - corregge il grafo "bidirezionale", che ora e' una catena
%      1<->2<->3 TOTALMENTE simmetrica (serve per la diagonalizzazione
%      ortogonale di Lp usata nel loop shaping, Section IV);
%    - aggiunge lo scenario di model mismatch (Section VI, Proposition 2);
%    - aggiunge l'osservatore di Luenberger distribuito per lo
%      State-Feedback (Section III.B, Proposition sulla separazione);
%    - i nomi dei file immagine vengono dedotti AUTOMATICAMENTE dal
%      pannello di controllo, coerenti con i nomi usati nel paper — non
%      serve piu' rinominare a mano ad ogni run.
% =========================================================================

%% =========================================================================
%  PANNELLO DI CONTROLLO — modifica solo questa sezione
% =========================================================================

% Strategia di controllo distribuito:
%   1 -> Loop-Shaping (PID, azione integrale sul leader)   -> grafo BIDIREZIONALE 1<->2<->3
%   2 -> State-Feedback (Riccati [+ Observer opzionale])   -> grafo UNIDIREZIONALE 1->2->3
STRATEGIA_CONTROLLO = 1;

% Scenario di simulazione:
%   1 -> Nominale            (nessun disturbo esterno)
%   2 -> Disturbo costante   (es. vento, pendenza)
%   3 -> Disturbo sinusoidale
%   4 -> Model mismatch      (phi_hat, B_hat != phi, B nella legge di FL)
SCENARIO_SIMULAZIONE = 4;

% Opzioni fisiche:
USE_NOISE       = false;   % true = rumore di misura sui sensori (std = 2 cm)
ACTIVATE_BOUNDS = false;   % true = saturazione attuatori (|nu| <= nu_max)

% Osservatore distribuito (ha effetto SOLO se STRATEGIA_CONTROLLO == 2 e
% SCENARIO_SIMULAZIONE != 4: le due estensioni non sono combinate in
% questa versione, seguendo la struttura sperimentale del paper, dove
% l'osservatore e il model mismatch sono validati come esperimenti separati).
USE_OBSERVER = false;

% Errore relativo di modello usato SOLO se SCENARIO_SIMULAZIONE == 4
MISMATCH_DELTA = 0.15;   % 15% di errore parametrico su phi_i, B_i

% Cartella di output per i grafici (deve esistere: mkdir('Foto') una volta sola):
output_dir = 'Foto';

%% =========================================================================
%  GUARDIE DI COERENZA (impediscono combinazioni non previste dal paper)
% =========================================================================

if USE_OBSERVER && STRATEGIA_CONTROLLO ~= 2
    warning('USE_OBSERVER ha effetto solo con STRATEGIA_CONTROLLO = 2 (State-Feedback). Ignorato.');
    USE_OBSERVER = false;
end
if USE_OBSERVER && SCENARIO_SIMULAZIONE == 4
    warning('Osservatore e model mismatch non sono combinati in questa versione. USE_OBSERVER disattivato.');
    USE_OBSERVER = false;
end

%% =========================================================================
%  SISTEMA LINEARIZZATO — doppio integratore 2D
% =========================================================================

A0 = [0, 1, 0, 0;
      0, 0, 0, 0;
      0, 0, 0, 1;
      0, 0, 0, 0];

B0 = [0, 0;
      1, 0;
      0, 0;
      0, 1];

% Matrice di uscita: misuriamo solo la posizione [px; py]
C0 = [1, 0, 0, 0;
      0, 0, 1, 0];

A_global = blkdiag(A0, A0, A0);
B_global = blkdiag(B0, B0, B0);

%% =========================================================================
%  GRAFO DI COMUNICAZIONE — imposto automaticamente dalla strategia
%
%  Aadj(i,j) = 1 significa che l'agente i RICEVE informazioni dall'agente j.
%  R1 e' il leader: e' pinnato al riferimento globale tramite il guadagno gamma.
% =========================================================================

switch STRATEGIA_CONTROLLO
    case 1
        % Loop-Shaping: catena TOTALMENTE bidirezionale 1<->2<->3.
        % Necessaria per la simmetria di Lp e la diagonalizzazione
        % ortogonale usata nella scomposizione modale di S_i^p(s)
        % (Section IV del paper).
        Aadj = [0, 1, 0;
                1, 0, 1;
                0, 1, 0];
        rete_desc = 'Catena bidirezionale 1<->2<->3 (Loop-Shaping)';
    case 2
        % State-Feedback: catena unidirezionale 1->2->3.
        Aadj = [0, 0, 0;
                1, 0, 0;
                0, 1, 0];
        rete_desc = 'Catena unidirezionale 1->2->3 (State-Feedback)';
    otherwise
        error('STRATEGIA_CONTROLLO deve essere 1 o 2.');
end

L_chain = diag(sum(Aadj, 2)) - Aadj;
gamma   = 1.2;
Pin     = diag([1, 0, 0]);
Lp      = L_chain + gamma * Pin;
rho_min = min(eig(Lp));

fprintf('--- TOPOLOGIA ---\n');
fprintf('%s\n', rete_desc);
fprintf('Autovalori Lp: %s\n', num2str(eig(Lp)'));
fprintf('rho_min = %.4f\n', rho_min);

eig_L = sort(eig(L_chain));
if abs(eig_L(1)) > 1e-10
    warning('Grafo non connesso! Verificare Aadj.');
else
    fprintf('Connettivita'' verificata.\n\n');
end

%% =========================================================================
%  GEOMETRIA DI FORMAZIONE — triangolo equilatero
% =========================================================================

ell = 2;   % lato del triangolo [m]

H = [ [ 0;              0;  0;       0], ...
      [-ell*sqrt(3)/2;  0; -ell/2;   0], ...
      [-ell*sqrt(3)/2;  0; +ell/2;   0] ];

%% =========================================================================
%  SINTESI DEL CONTROLLORE
% =========================================================================

switch STRATEGIA_CONTROLLO

    case 1
        % --- PID / Loop-Shaping (con azione integrale sul leader) ---
        fprintf('--- CONTROLLORE: PID / Loop-Shaping ---\n');

        omega_c = 4.5;
        Kp = omega_c^2 / (3.236 * rho_min);
        Kd = omega_c * 0.951 / rho_min;
        K_i = Kp / 10;

        K_pd = [Kp, Kd,  0,  0;
                 0,  0, Kp, Kd];

        fprintf('omega_c = %.2f rad/s\n', omega_c);
        fprintf('Kp = %.4f,  Kd = %.4f,  Ki = %.4f\n\n', Kp, Kd, K_i);

        is_pid_active = true;
        F_obs = zeros(4, 2);   % non usato in questa strategia

    case 2
        % --- State-Feedback (Riccati [+ Observer opzionale]) ---
        fprintf('--- CONTROLLORE: State-Feedback (Riccati) ---\n');

        Q = diag([10, 1, 10, 1]);
        R = eye(2) * 1.5;

        P     = care(A0, B0, Q, R);
        K_lqr = R \ (B0' * P);

        c_min  = 1 / (2 * rho_min);
        c_gain = c_min + 0.5;
        K_pd   = c_gain * K_lqr;

        fprintf('c_gain = %.4f  (c_min = %.4f)\n', c_gain, c_min);
        disp('Matrice K distribuita (2x4):'); disp(K_pd);

        % Osservatore di Luenberger (Section III.B): F risolve l'ARE
        % duale, esattamente come K risolve l'ARE primale poco sopra.
        %   A0*Po + Po*A0' - Po*C0'*W^-1*C0*Po + V = 0,   F0 = Po*C0'*W^-1
        V = diag([10, 1, 10, 1]);
        W = eye(2) * 1.5;
        Po = care(A0', C0', V, W);
        F0 = Po * C0' / W;

        disp('Guadagno osservatore locale F0 (4x2):'); disp(F0);
        fprintf('Autovalori (A0 - F0*C0): %s\n\n', num2str(eig(A0 - F0*C0)'));

        is_pid_active = false;
        K_i = 0;

        % Retrocompatibilita' con il resto dello script
        F_obs = F0;
end

%% =========================================================================
%  TRAIETTORIA DI RIFERIMENTO — cerchio percorso a velocita' costante
% =========================================================================

Rc   = 3;
om_r = 0.4;
rc   = [5; 5];

refpos = @(t) rc + Rc *        [cos(om_r*t);  sin(om_r*t)];
refvel = @(t) Rc * om_r *      [-sin(om_r*t); cos(om_r*t)];
refacc = @(t) -Rc * om_r^2 *   [cos(om_r*t);  sin(om_r*t)];

%% =========================================================================
%  CONDIZIONI INIZIALI
% =========================================================================

x1_0 = [rc(1)+Rc;  0;  rc(2);  0];
x2_0 = [2;         0; -1;      0];
x3_0 = [-1;        0;  3;      0];

X0 = [x1_0; x2_0; x3_0];

%% =========================================================================
%  SIMULAZIONE
% =========================================================================

tspan = [0, 30];
opts  = odeset('RelTol', 1e-3, 'AbsTol', 1e-4);
NU_MAX = 3;   % limite fisico |nu| <= NU_MAX quando ACTIVATE_BOUNDS = true

% BUGFIX (integrator windup, vedi PID_wrapper.m): quando la strategia e'
% PID/Loop-Shaping, i bound NON vanno applicati dentro multi_agent_dynamics
% (che vede solo la parte P+D), altrimenti l'azione integrale del leader,
% sommata dopo, bypasserebbe la saturazione e potrebbe crescere senza
% limite. La saturazione del comando COMPLETO (P+D+I) viene applicata
% dentro PID_wrapper, a valle della somma con l'integrale.
bounds_for_nominal = ACTIVATE_BOUNDS && ~is_pid_active;

% Dinamica nominale (o di mismatch) usata come base
if SCENARIO_SIMULAZIONE == 4
    % --- Model mismatch: dinamica NONLINEARE vera, FL calcolata sul
    %     modello "hat" (Proposition 2 / Section VI del paper) ---
    fprintf('Simulazione: MODEL MISMATCH (delta = %.2f)...\n', MISMATCH_DELTA);
    multiagent_dyn_nominal = @(t, X) multi_agent_dynamics_mismatch(t, X, ...
        Aadj, H, K_pd, gamma, refpos, refvel, refacc, ...
        USE_NOISE, bounds_for_nominal, MISMATCH_DELTA);
    dist_func = @(t) zeros(12, 1);
else
    multiagent_dyn_nominal = @(t, X) multi_agent_dynamics(t, X, ...
        A_global, B_global, Aadj, H, K_pd, gamma, ...
        refpos, refvel, refacc, USE_NOISE, bounds_for_nominal);

    switch SCENARIO_SIMULAZIONE
        case 1
            fprintf('Simulazione: NOMINALE...\n');
            dist_func = @(t) zeros(12, 1);
        case 2
            fprintf('Simulazione: DISTURBO COSTANTE...\n');
            d_x = 0.5; d_y = 0.3;
            dist_vec = zeros(12, 1);
            dist_vec([2, 6, 10]) = d_x;
            dist_vec([4, 8, 12]) = d_y;
            dist_func = @(t) dist_vec;
        case 3
            fprintf('Simulazione: DISTURBO SINUSOIDALE...\n');
            A_x = 1.5; omega_x = 2.0;
            A_y = 1.0; omega_y = 4.0;
            dist_func = @(t) [
                0; A_x*sin(omega_x*t); 0; A_y*cos(omega_y*t);
                0; A_x*sin(omega_x*t); 0; A_y*cos(omega_y*t);
                0; A_x*sin(omega_x*t); 0; A_y*cos(omega_y*t)
            ];
    end
end

% Costruzione della dinamica finale da integrare + condizioni iniziali,
% a seconda della combinazione strategia / osservatore
if is_pid_active
    % PID: stato aumentato con 2 integratori (leader). I bound (se
    % attivi) sono applicati DENTRO PID_wrapper, dopo l'azione
    % integrale — vedi bugfix sopra.
    X0_sim = [X0; 0; 0];
    multiagent_dyn = @(t, X_aug) PID_wrapper( ...
        t, X_aug, multiagent_dyn_nominal, dist_func, K_i, refpos, ...
        ACTIVATE_BOUNDS, NU_MAX);
    aug_mode = 'pid';

elseif USE_OBSERVER
    % State-Feedback + Osservatore: stato aumentato [X_true; X_hat] (24x1).
    % Stima iniziale nulla per mostrare esplicitamente il transitorio di
    % convergenza dell'errore di stima (Fig. osservatore_errore_stima).
    Xhat0  = zeros(12, 1);
    X0_sim = [X0; Xhat0];
    multiagent_dyn = @(t, X_aug) multi_agent_dynamics_observer(t, X_aug, ...
        A_global, B_global, C0, Aadj, H, K_pd, gamma, F_obs, ...
        refpos, refvel, refacc, USE_NOISE, ACTIVATE_BOUNDS) ...
        + [dist_func(t); zeros(12, 1)];
    aug_mode = 'observer';

else
    % SF senza osservatore, o model mismatch: dinamica diretta + disturbo
    X0_sim = X0;
    multiagent_dyn = @(t, X) multiagent_dyn_nominal(t, X) + dist_func(t);
    aug_mode = 'plain';
end

[t_sim, X_sim_raw] = ode45(multiagent_dyn, tspan, X0_sim, opts);

X_sim = X_sim_raw(:, 1:12);
switch aug_mode
    case 'pid'
        Z_sim    = X_sim_raw(:, 13:14);
        Xhat_sim = [];
    case 'observer'
        Z_sim    = [];
        Xhat_sim = X_sim_raw(:, 13:24);
    otherwise
        Z_sim    = [];
        Xhat_sim = [];
end

fprintf('Completata: %d punti temporali.\n\n', length(t_sim));

%% =========================================================================
%  POST-PROCESSING — errori, ingressi fisici e (se attivo) errore di stima
% =========================================================================

Nt      = length(t_sim);
n_agent = 4;

e_track = zeros(1, Nt);
e_form2 = zeros(1, Nt);
e_form3 = zeros(1, Nt);
U1 = zeros(2, Nt);
U2 = zeros(2, Nt);
U3 = zeros(2, Nt);

use_observer_now = strcmp(aug_mode, 'observer');
if use_observer_now
    e_obs1 = zeros(1, Nt);
    e_obs2 = zeros(1, Nt);
    e_obs3 = zeros(1, Nt);
end

for k = 1:Nt
    tk = t_sim(k);

    x1k = X_sim(k, 1:4)';
    x2k = X_sim(k, 5:8)';
    x3k = X_sim(k, 9:12)';
    xvec = {x1k, x2k, x3k};

    if use_observer_now
        xh1k = Xhat_sim(k, 1:4)';
        xh2k = Xhat_sim(k, 5:8)';
        xh3k = Xhat_sim(k, 9:12)';
        ctrl_vec = {xh1k, xh2k, xh3k};   % il controllore usa le STIME

        e_obs1(k) = norm(x1k - xh1k);
        e_obs2(k) = norm(x2k - xh2k);
        e_obs3(k) = norm(x3k - xh3k);
    else
        ctrl_vec = xvec;                 % il controllore usa lo stato vero
    end

    rp  = refpos(tk); rv = refvel(tk); ra = refacc(tk);
    xr  = [rp(1); rv(1); rp(2); rv(2)];
    uff = [ra(1); ra(2)];

    e_track(k) = norm(xr  - x1k);
    e_form2(k) = norm((x2k - x1k) - (H(:,2) - H(:,1)));
    e_form3(k) = norm((x3k - x1k) - (H(:,3) - H(:,1)));

    % Ricalcolo ingresso virtuale nu_i (usando ctrl_vec: stime o stato vero)
    nu_cell = cell(3,1);
    for i = 1:3
        xi_c = ctrl_vec{i};
        epsi = zeros(n_agent, 1);
        for j = 1:3
            if Aadj(i,j) > 0
                xj_c = ctrl_vec{j};
                epsi = epsi + Aadj(i,j) * ((xj_c - xi_c) - (H(:,j) - H(:,i)));
            end
        end
        nu_form = K_pd * epsi;
        if i == 1
            nu_cell{i} = nu_form + gamma * K_pd * (xr - xi_c) + uff;
            if is_pid_active
                nu_cell{1}(1) = nu_cell{1}(1) - K_i * Z_sim(k, 1);
                nu_cell{1}(2) = nu_cell{1}(2) - K_i * Z_sim(k, 2);
            end
        else
            nu_cell{i} = nu_form + uff;
        end
    end

    % Ingressi fisici tramite FL: sul modello vero, oppure sul modello
    % "hat" se siamo nello scenario di model mismatch
    if SCENARIO_SIMULAZIONE == 4
        [phi1h, B1h] = agent_model(1, x1k, MISMATCH_DELTA);
        [phi2h, B2h] = agent_model(2, x2k, MISMATCH_DELTA);
        [phi3h, B3h] = agent_model(3, x3k, MISMATCH_DELTA);
        U1(:,k) = B1h \ (nu_cell{1} - phi1h);
        U2(:,k) = B2h \ (nu_cell{2} - phi2h);
        U3(:,k) = B3h \ (nu_cell{3} - phi3h);
    else
        U1(:,k) = control_law_agent1(x1k, nu_cell{1});
        U2(:,k) = control_law_agent2(x2k, nu_cell{2});
        U3(:,k) = control_law_agent3(x3k, nu_cell{3});
    end
end

fprintf('Errore tracking finale  (R1): %.4f m\n', e_track(end));
fprintf('Errore formazione finale (R2): %.4f m\n', e_form2(end));
fprintf('Errore formazione finale (R3): %.4f m\n', e_form3(end));
if use_observer_now
    fprintf('Errore di stima finale (R1,R2,R3): %.4f, %.4f, %.4f m\n', ...
        e_obs1(end), e_obs2(end), e_obs3(end));
end
fprintf('\n');

%% =========================================================================
%  NOMI FILE AUTOMATICI — dedotti dal pannello, coerenti col paper
%
%  Con questa logica NON serve piu' rinominare a mano ad ogni run: basta
%  impostare il pannello di controllo e lanciare lo script. Se una
%  stringa resta vuota ('') significa che quella figura non e' richiesta
%  dal paper per la combinazione corrente, e non viene salvata.
% =========================================================================

fname_traj = '';
fname_err  = '';
fname_in   = '';

if STRATEGIA_CONTROLLO == 2   % --- State-Feedback ---
    if SCENARIO_SIMULAZIONE == 4
        fname_err = 'sf_model_mismatch_tracking.png';
        fname_in  = 'sf_model_mismatch_ingressi.png';
    elseif use_observer_now
        fname_err = 'osservatore_tracking.png';
        % fname_traj/fname_in lasciati vuoti: non richiesti dal paper qui
    elseif USE_NOISE && SCENARIO_SIMULAZIONE == 1
        fname_traj = 'disturbo_costante_traiettorie.png';
        fname_err  = 'disturbo_costante_tracking.png';
        fname_in   = 'disturbo_costante_ingressi.png';
    elseif USE_NOISE && SCENARIO_SIMULAZIONE == 3
        fname_traj = 'disturbo_sinusoidale_traiettorie.png';
        fname_err  = 'disturbo_sinusoidale_tracking.png';
        fname_in   = 'disturbo_sinusoidale_ingressi.png';
    else
        fname_traj = 'grafo_catena_traiettorie.png';
        fname_err  = 'grafo_catena_tracking.png';
        fname_in   = 'grafo_catena_ingressi.png';
    end
else   % --- Loop-Shaping ---
    if SCENARIO_SIMULAZIONE == 4
        fname_err = 'ls_model_mismatch_tracking.png';
        fname_in  = 'ls_model_mismatch_ingressi.png';
    elseif SCENARIO_SIMULAZIONE == 2
        fname_traj = 'posizioni_disturbo.png';
        fname_err  = 'formation_errors_disturbo.png';
        fname_in   = 'ingressi_disturbo.png';
    elseif ACTIVATE_BOUNDS
        fname_traj = 'posizioni_att.png';
        fname_err  = 'formation_errors_att.png';
        fname_in   = 'ingressi_att.png';
    elseif USE_NOISE
        fname_traj = 'ls_disturbo_costante_traiettorie.png';
        fname_err  = 'ls_disturbo_costante_tracking.png';
        fname_in   = 'ls_disturbo_costante_ingressi.png';
    else
        fname_traj = 'fig1_posizioni.png';
        fname_err  = 'fig2_formation_errors.png';
        fname_in   = 'fig3_ingressi.png';
    end
end

fprintf('--- FILE CHE VERRANNO SALVATI IN "%s" ---\n', output_dir);
if ~isempty(fname_traj), fprintf('  %s\n', fname_traj); end
if ~isempty(fname_err),  fprintf('  %s\n', fname_err);  end
if ~isempty(fname_in),   fprintf('  %s\n', fname_in);   end
if use_observer_now,     fprintf('  osservatore_errore_stima.png\n'); end
fprintf('\n');

%% =========================================================================
%  GRAFICI
% =========================================================================

colors = {[0.00 0.45 0.74],   % blu    — R1
          [0.85 0.33 0.10],   % arancio — R2
          [0.47 0.67 0.19]};  % verde  — R3

white_ax = @(ax) set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
                         'GridColor', 'k', 'LineWidth', 1.0);

% --- Figura 1: Traiettorie XY ---
fig1 = figure('Name', 'Traiettorie', 'Color', 'w');
hold on; grid on; axis equal;

th = linspace(0, 2*pi, 300);
plot(rc(1)+Rc*cos(th), rc(2)+Rc*sin(th), 'k--', 'LineWidth', 1.2, ...
    'DisplayName', 'Riferimento');
plot(X_sim(:,1),  X_sim(:,3),  '-',  'Color', colors{1}, 'LineWidth', 2.0, 'DisplayName', 'R1');
plot(X_sim(:,5),  X_sim(:,7),  '--', 'Color', colors{2}, 'LineWidth', 1.6, 'DisplayName', 'R2');
plot(X_sim(:,9),  X_sim(:,11), '-.', 'Color', colors{3}, 'LineWidth', 1.6, 'DisplayName', 'R3');

for i = 1:3
    idx = (i-1)*4;
    plot(X0(idx+1), X0(idx+3), 'o', 'Color', colors{i}, ...
        'MarkerFaceColor', colors{i}, 'MarkerSize', 9, 'HandleVisibility', 'off');
end

pf = [X_sim(end,1), X_sim(end,3);
      X_sim(end,5), X_sim(end,7);
      X_sim(end,9), X_sim(end,11)];
fill(pf(:,1), pf(:,2), [0.8 0.8 0.8], 'FaceAlpha', 0.2, ...
    'EdgeColor', [0.5 0.5 0.5], 'LineWidth', 1.2, 'DisplayName', 'Formazione finale');

xlabel('x [m]'); ylabel('y [m]');
title('Traiettorie — Formazione triangolare');
legend('Location', 'best');
white_ax(gca);
if ~isempty(fname_traj)
    saveas(fig1, fullfile(output_dir, fname_traj));
end

% --- Figura 2: Errori di tracking e formazione ---
fig2 = figure('Name', 'Errori', 'Color', 'w');

subplot(3,1,1);
plot(t_sim, e_track, 'Color', colors{1}, 'LineWidth', 1.8);
grid on; ylabel('||e_{track}|| [m]'); xlim([0 tspan(2)]);
title('Tracking error — R1 vs riferimento'); white_ax(gca);

subplot(3,1,2);
plot(t_sim, e_form2, 'Color', colors{2}, 'LineWidth', 1.6);
grid on; ylabel('||e_{form}|| [m]'); xlim([0 tspan(2)]);
title('Formation error — R2'); white_ax(gca);

subplot(3,1,3);
plot(t_sim, e_form3, 'Color', colors{3}, 'LineWidth', 1.6);
grid on; ylabel('||e_{form}|| [m]'); xlim([0 tspan(2)]);
title('Formation error — R3'); xlabel('t [s]'); white_ax(gca);

if ~isempty(fname_err)
    saveas(fig2, fullfile(output_dir, fname_err));
end

% --- Figura 3: Ingressi fisici ---
fig3 = figure('Name', 'Ingressi fisici', 'Color', 'w');
agent_labels = {'R1 (leader)', 'R2', 'R3'};
U_all = {U1, U2, U3};

for i = 1:3
    Ui = U_all{i};

    subplot(3, 2, 2*i-1);
    plot(t_sim, Ui(1,:), 'Color', colors{i}, 'LineWidth', 1.5);
    grid on; ylabel('u_x [N]'); xlim([0 tspan(2)]);
    title(sprintf('%s — asse X', agent_labels{i}));
    if i == 3, xlabel('t [s]'); end
    white_ax(gca);

    subplot(3, 2, 2*i);
    plot(t_sim, Ui(2,:), 'Color', colors{i}, 'LineWidth', 1.5, 'LineStyle', '--');
    grid on; ylabel('u_y [N]'); xlim([0 tspan(2)]);
    title(sprintf('%s — asse Y', agent_labels{i}));
    if i == 3, xlabel('t [s]'); end
    white_ax(gca);
end

if ~isempty(fname_in)
    saveas(fig3, fullfile(output_dir, fname_in));
end

% --- Figura 4 (solo se osservatore attivo): errore di stima ---
if use_observer_now
    fig4 = figure('Name', 'Errore di stima', 'Color', 'w');
    hold on; grid on;
    plot(t_sim, e_obs1, 'Color', colors{1}, 'LineWidth', 1.8, 'DisplayName', 'R1');
    plot(t_sim, e_obs2, 'Color', colors{2}, 'LineWidth', 1.6, 'DisplayName', 'R2');
    plot(t_sim, e_obs3, 'Color', colors{3}, 'LineWidth', 1.6, 'DisplayName', 'R3');
    xlabel('t [s]'); ylabel('||x_i - xhat_i|| [m]');
    title('Errore di stima dell''osservatore locale');
    legend('Location', 'best');
    white_ax(gca);
    saveas(fig4, fullfile(output_dir, 'osservatore_errore_stima.png'));
end

fprintf('Simulazione, grafici e salvataggio completati.\n');

% NOTA: la funzione PID_wrapper (usata per la strategia Loop-Shaping) e'
% definita nel file a parte PID_wrapper.m, che deve trovarsi nello stesso
% path di questo script.