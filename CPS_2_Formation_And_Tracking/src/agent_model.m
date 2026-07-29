function [phi, B] = agent_model(i, xi, delta)
% AGENT_MODEL  Termine di deriva phi_i(p,v) e matrice di disaccoppiamento
% B_i(p,v) dell'agente i, con un fattore di mismatch parametrico relativo
% opzionale "delta".
%
%   [phi, B] = agent_model(i, xi, delta)
%
%   i     - indice dell'agente (1, 2 o 3)
%   xi    - stato dell'agente, xi = [px; vx; py; vy]
%   delta - errore relativo di modello (default 0 = modello vero).
%           delta = 0      => (phi, B) = (phi_i, B_i)       [modello VERO]
%           delta ~= 0     => (phi, B) = (phi_hat_i, B_hat_i) [modello STIMATO]
%           usato SOLO all'interno della legge di feedback-linearizzazione
%           per lo scenario di robustezza a incertezza di modello
%           (Section VI / Proposition 2 del paper).
%
% Le espressioni di phi_i e B_i per i tre agenti sono quelle derivate in
% agents.m / io_fl_mimo.m (Section II del paper).

    if nargin < 3
        delta = 0;
    end

    px = xi(1); vx = xi(2);
    py = xi(3); vy = xi(4);

    switch i
        case 1
            phi = [-0.35*vx - 0.08*vx*abs(vx);
                   -0.45*vy - 0.10*vy*abs(vy)];
            B   = [1/1.2,  0;
                   0,      1/1.2];

        case 2
            phi = [-0.40*vx;
                   -0.55*vy];
            B   = [1/(1+0.25*sin(px)^2),  0;
                   0,                     1/(1+0.30*cos(py)^2)];

        case 3
            phi = [-0.30*vx + 0.15*sin(py)*vy;
                   -0.35*vy + 0.15*cos(px)*vx];
            B   = [1+0.20*cos(py)^2,  0.08*sin(px);
                   0.08*sin(py),      1+0.20*sin(px)^2];

        otherwise
            error('agent_model: indice agente non valido (usare 1, 2 o 3).');
    end

    % Perturbazione relativa applicata SOLO se delta ~= 0 (modello "hat")
    phi = (1 + delta) * phi;
    B   = (1 + delta) * B;
end
