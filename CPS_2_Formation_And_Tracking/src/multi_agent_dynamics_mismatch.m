% Dinamica NON LINEARE vera dei tre agenti, con la legge di
% feedback-linearizzazione calcolata su un modello "hat" affetto da un
% errore parametrico relativo "delta" rispetto al modello vero.
%
% A differenza di multi_agent_dynamics.m — che sfrutta la cancellazione
% esatta phi=phi_hat, B=B_hat per integrare direttamente il doppio
% integratore lineare X_dot = A_global*X + B_global*nu — qui phi ~= phi_hat
% e B ~= B_hat, quindi la cancellazione NON e' piu' esatta: bisogna
% integrare davvero la dinamica nonlineare di ciascun agente.
% Corrisponde alla Proposition 2 (robustezza a incertezza di modello) e
% alla Sezione VI del paper ("Experimental Validation of Robustness to
% Model Uncertainty").
%
% Firma identica a multi_agent_dynamics.m, con l'aggiunta del parametro
% "delta" in coda.

function X_dot_global = multi_agent_dynamics_mismatch(t, X, Aadj, H, K, gamma, ...
                                                        refpos, refvel, refacc, ...
                                                        use_noise, activate_bounds, ...
                                                        delta)

    N = 3;   % numero di agenti
    n = 4;   % dimensione stato singolo agente [px; vx; py; vy]

    std_noise = 0.02;

    x1 = X(1:4); x2 = X(5:8); x3 = X(9:12);
    xvec = {x1, x2, x3};

    rp = refpos(t); rv = refvel(t); ra = refacc(t);
    xr  = [rp(1); rv(1); rp(2); rv(2)];
    uff = [ra(1); ra(2)];

    %% Controllore distribuito (identico a multi_agent_dynamics.m)
    nu_cell = cell(N, 1);
    for i = 1:N
        xi = xvec{i};

        if use_noise
            rng(round(t * 1000) + i * 100);
            xi_noise = xi;
            xi_noise(1) = xi(1) + std_noise * randn();
            xi_noise(3) = xi(3) + std_noise * randn();
        else
            xi_noise = xi;
        end

        epsi = zeros(n, 1);
        for j = 1:N
            if Aadj(i, j) > 0
                xj = xvec{j};
                if use_noise
                    rng(round(t * 1000) + j * 100 + i * 10);
                    xj_noise = xj;
                    xj_noise(1) = xj(1) + std_noise * randn();
                    xj_noise(3) = xj(3) + std_noise * randn();
                else
                    xj_noise = xj;
                end
                epsi = epsi + Aadj(i,j) * ((xj_noise - xi_noise) - (H(:,j) - H(:,i)));
            end
        end

        nu_form = K * epsi;
        if i == 1
            nu_cell{i} = nu_form + gamma * K * (xr - xi_noise) + uff;
        else
            nu_cell{i} = nu_form + uff;
        end
    end

    if activate_bounds
        nu_max = 3;
        for i = 1:N
            nu_cell{i} = max(min(nu_cell{i}, nu_max), -nu_max);
        end
    end

    %% Dinamica NONLINEARE vera, con u_i calcolato sul modello "hat"
    X_dot_global = zeros(12, 1);
    for i = 1:N
        xi   = xvec{i};
        nu_i = nu_cell{i};

        % Modello stimato (hat), usato SOLO nella legge di FL
        [phi_hat, B_hat] = agent_model(i, xi, delta);
        u_i = B_hat \ (nu_i - phi_hat);

        % Modello vero (delta = 0), usato per la dinamica reale del robot
        [phi_true, B_true] = agent_model(i, xi, 0);
        v_dot = phi_true + B_true * u_i;

        idx = (i - 1) * 4;
        X_dot_global(idx + 1) = xi(2);     % px_dot = vx
        X_dot_global(idx + 2) = v_dot(1);  % vx_dot
        X_dot_global(idx + 3) = xi(4);     % py_dot = vy
        X_dot_global(idx + 4) = v_dot(2);  % vy_dot
    end
end
