function dX_aug = PID_wrapper(t, X_aug, nominal_dyn, dist_func, K_i, refpos, ...
                               activate_bounds, nu_max)
% PID_WRAPPER  Gestisce lo stato aumentato X_aug = [X_robots(12x1); z_integral(2x1)]
% per la strategia Loop-Shaping/PID, aggiungendo l'azione integrale sul
% leader (Section IV del paper).
%
% BUGFIX (integrator windup): nella versione precedente la saturazione
% |nu| <= nu_max veniva applicata SOLO alla parte proporzionale-derivativa
% dentro "nominal_dyn", e l'azione integrale veniva sommata DOPO,
% bypassando completamente il limite fisico dell'attuatore. Con
% USE_NOISE + ACTIVATE_BOUNDS attivi insieme, l'errore residuo dovuto al
% rumore manteneva l'integratore in crescita continua senza che nulla lo
% fermasse: il comando finale non era piu' limitato e il sistema
% divergeva (verificato: errore di tracking fino a ~5*10^8 m).
%
% Fix (in due parti):
%  1) il chiamante deve passare a "nominal_dyn" i bound DISATTIVATI
%     (activate_bounds=false in multi_agent_dynamics), cosi' la
%     saturazione viene applicata QUI, DOPO aver sommato anche il
%     termine integrale: il limite fisico agisce sul comando VERO e
%     completo (P+D+I per il leader, P+D per i follower).
%  2) anti-windup ad integrazione condizionata: quando il canale e'
%     saturo, l'integratore si "congela" se il suo stesso moto
%     approfondirebbe la saturazione, e continua a integrare solo se il
%     suo moto aiuta a uscirne.

    if nargin < 7, activate_bounds = false; end
    if nargin < 8, nu_max = 3; end

    X_robots   = X_aug(1:12);
    z_integral = X_aug(13:14);

    % Dinamica nominale (P+D+feedforward, NON ancora saturata) + disturbo
    dX_robots = nominal_dyn(t, X_robots) + dist_func(t);

    % Comando completo del leader (P+D+I), prima della saturazione
    accel_leader_unsat = [dX_robots(2); dX_robots(4)] - K_i * z_integral;

    if activate_bounds
        accel_leader_sat = max(min(accel_leader_unsat, nu_max), -nu_max);
        % Satura anche i follower (solo P+D+FF, nessun integratore coinvolto)
        dX_robots(6)  = max(min(dX_robots(6),  nu_max), -nu_max);   % R2, asse x
        dX_robots(8)  = max(min(dX_robots(8),  nu_max), -nu_max);   % R2, asse y
        dX_robots(10) = max(min(dX_robots(10), nu_max), -nu_max);   % R3, asse x
        dX_robots(12) = max(min(dX_robots(12), nu_max), -nu_max);   % R3, asse y
    else
        accel_leader_sat = accel_leader_unsat;
    end

    dX_robots(2) = accel_leader_sat(1);
    dX_robots(4) = accel_leader_sat(2);

    % Dinamica dell'integratore: accumula l'errore di posizione di R1
    p_ref = refpos(t);
    dz = [X_robots(1) - p_ref(1);
          X_robots(3) - p_ref(2)];

    if activate_bounds
        overflow = accel_leader_unsat - accel_leader_sat;   % 0 se non saturo
        for a = 1:2
            is_sat = (overflow(a) ~= 0);
            deepens_saturation = is_sat && (sign(overflow(a)) == sign(dz(a)));
            if deepens_saturation
                dz(a) = 0;   % congela l'integratore su quell'asse
            end
        end
    end

    dX_aug = [dX_robots; dz];
end
