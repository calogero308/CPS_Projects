% Dinamica del sistema multiagente con osservatore di Luenberger locale
% distribuito (Section III.B del paper, Proposition sulla separazione
% controllore/osservatore).
%
% Stato aumentato:  X_aug = [X_true (12x1); X_hat (12x1)]
%   X_true — stato VERO dei tre agenti (quello realmente integrato)
%   X_hat  — stima locale x_hat_i di ciascun agente, con dinamica propria
%
% Punto chiave (vedi Proposition nel paper): il controllore calcola nu_i
% usando le STIME x_hat_i (non gli stati veri x_i) — e' esattamente
% l'ipotesi sotto cui vale la separazione controllore/osservatore.

function Xdot_aug = multi_agent_dynamics_observer(t, X_aug, A_global, B_global, C0, ...
                                                   Aadj, H, K, gamma, F_obs, ...
                                                   refpos, refvel, refacc, ...
                                                   use_noise, activate_bounds)

    N = 3;   % numero di agenti
    n = 4;   % dimensione stato singolo agente

    std_noise = 0.02;

    A0 = [0, 1, 0, 0;
          0, 0, 0, 0;
          0, 0, 0, 1;
          0, 0, 0, 0];
    B0 = [0, 0;
          1, 0;
          0, 0;
          0, 1];

    X_true = X_aug(1:12);
    X_hat  = X_aug(13:24);

    x1 = X_true(1:4);  x2 = X_true(5:8);  x3 = X_true(9:12);
    x_vec = {x1, x2, x3};

    xh1 = X_hat(1:4);  xh2 = X_hat(5:8);  xh3 = X_hat(9:12);
    xhat_vec = {xh1, xh2, xh3};

    rp = refpos(t); rv = refvel(t); ra = refacc(t);
    xr  = [rp(1); rv(1); rp(2); rv(2)];
    uff = [ra(1); ra(2)];

    %% Controllore: usa le STIME x_hat_i, non gli stati veri
    nu_cell = cell(N, 1);
    for i = 1:N
        xhi = xhat_vec{i};
        epsi = zeros(n, 1);
        for j = 1:N
            if Aadj(i, j) > 0
                xhj = xhat_vec{j};
                epsi = epsi + Aadj(i,j) * ((xhj - xhi) - (H(:,j) - H(:,i)));
            end
        end
        nu_form = K * epsi;
        if i == 1
            nu_cell{i} = nu_form + gamma * K * (xr - xhi) + uff;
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
    nu = [nu_cell{1}; nu_cell{2}; nu_cell{3}];

    %% Dinamica vera (doppio integratore: FL esatta => shortcut lineare valido)
    Xdot_true = A_global * X_true + B_global * nu;

    %% Dinamica dell'osservatore locale, agente per agente
    %  x_hat_i_dot = A0*x_hat_i + B0*nu_i + F_obs*(y_i - C0*x_hat_i)
    Xdot_hat = zeros(12, 1);
    for i = 1:N
        xi   = x_vec{i};
        xhi  = xhat_vec{i};
        nu_i = nu_cell{i};

        yi = C0 * xi;   % misura di posizione (eventualmente rumorosa)
        if use_noise
            rng(round(t * 1000) + i * 777);
            yi = yi + std_noise * randn(2, 1);
        end

        xhat_dot_i = A0 * xhi + B0 * nu_i + F_obs * (yi - C0 * xhi);

        idx = (i - 1) * 4;
        Xdot_hat(idx + 1:idx + 4) = xhat_dot_i;
    end

    Xdot_aug = [Xdot_true; Xdot_hat];
end
