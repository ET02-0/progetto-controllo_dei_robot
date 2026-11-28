% RUN_CRAIG  Step 4b: coppia calcolata ADATTIVA (metodo di Craig, appunti 4.2.1)
% Richiede: params_rov, kin_maps, rov_dyn_terms, rov_regressor, rov_pi_nom, traj_ref, traj_params
%
% LEGGE DI CONTROLLO (CT con parametri stimati):
%     a_c   = ddq_d + Kv*ed + Kp*e
%     tau_q = Y(q, qd, qd, a_c) * pi_hat          (= M^ a_c + C^ qd + D^ qd + G^)
%     tau_nu = Lam' \ tau_q ;  f = T^+ tau_nu ;  saturazione a +-fmax
% DINAMICA DELL'ERRORE:  ee + Kv*ed + Kp*e = M^(-1) * Y(q,qd,qdd) * pi_tilde
%
% LEGGE DI ADATTAMENTO (Lyapunov, 4.15), con matrice di guadagno Gam (costante, SDP):
%     d(theta_hat)/dt = Gam * Yn' * M^(-T) * (P21*e + P22*ed),   A0'P + P A0 = -I
%   * "gamma*I"   : Gam = gam*I                                  (gradiente semplice)
%   * "Gam prec." : Gam = gam*(S/lmax + eps*I)^(-1),  S = media di Yn'Yn lungo il riferimento
%                   (precondizionamento costante: la prova di Lyapunov resta valida,
%                    perche' Gam e' simmetrica definita positiva e costante)
%
% PERCHE' IL GRADIENTE SEMPLICE CONVERGE LENTAMENTE (diagnosi, vedi sezione DIAGNOSI):
%   1) colonne quasi collineari: attrito lineare e quadratico (|coseno| 0.96-0.99) perche'
%      la velocita' di orbita e' quasi costante, quindi v e |v|v sono quasi proporzionali;
%   2) squilibrio di scala: energia di colonna dei parametri angolari ~0.01-0.03 contro ~1.4
%      di dF -> i parametri angolari imparano ~1e4 volte piu' lentamente a parita' di gam;
%   3) autovalori di Sigma che cadono sotto 1e-4 dopo la quarta direzione.
%
% LIMITI DEL METODO (da mostrare nel report):
%   - serve l'accelerazione misurata qdd: qui presa dall'impianto (ipotesi ideale);
%   - serve M^(-1): proiezione meff_hat >= 0.3*nominale;
%   - il precondizionamento amplifica le direzioni deboli (fino a 1/eps): funziona SOLO
%     con una traiettoria eccitante; sulla traiettoria semplice puo' peggiorare le stime.
%
% VALORI ATTESI (prototipo Python; w = 0.10, T = 150 s, gam = 50, eps = 1e-3):
%                         e_pos rms[90,150]   |pi_tilde| finale (normalizzato)
%   nominale  (tutti)       ~1e-8 m              0
%   payload   CT nominale   1.5e-1 m             4.35 (dF)
%             Craig BASE        3.0e-4           0.21
%             Craig BASE+prec   1.3e-2           27.9  <- stime fuori controllo
%             Craig RICCA       9.1e-4           0.15
%             Craig RICCA+prec  4.6e-4           0.07
%   drag      CT nominale   1.1e-2 m             1.51
%             Craig BASE        1.6e-3           1.23
%             Craig BASE+prec   9.0e-5           1.18
%             Craig RICCA       4.5e-3           0.56
%             Craig RICCA+prec  3.7e-5           0.02
%
% DURATA: alcuni minuti per simulazione. 3 scenari x 5 casi: ~15 simulazioni.
clear; clc; close all;

%% ---------------- Configurazione ----------------
scenarios = {'nominal', 'payload', 'drag'};
speeds    = 0.10;
T = 150;  wn = 1.5;  gam = 50;  eps_p = 1e-3;
IDX = [1:9, 13:19];                              % 16 parametri incogniti: meff(6), DLxyz(3), DQ(6), dF
pn  = params_rov();
pin = rov_pi_nom(pn);
scale = abs(pin);  scale(20) = abs(pin(22));  scale(21) = abs(pin(22));  scale(scale==0) = 1;
lb  = 0.3*pin(1:6);
A0 = [0 1; -wn^2 -2*wn];  K = kron(eye(2), A0.') + kron(A0.', eye(2));
P  = reshape(-K\reshape(eye(2),[],1), 2, 2);  P21 = P(2,1);  P22 = P(2,2);
tt = (0:0.2:T).';
names_idx = {'mx','my','mz','Jx','Jy','Jz','DLx','DLy','DLz','DQx','DQy','DQz','DQp','DQq','DQr','dF'};

% casi: etichetta, traiettoria (0 semplice / 1 arricchita), adattamento, precondizionamento
cfg = { 'CT nominale',      0, false, false;
        'Craig BASE',       0, true,  false;
        'Craig BASE+prec',  0, true,  true;
        'Craig RICCA',      1, true,  false;
        'Craig RICCA+prec', 1, true,  true };

%% ---------------- DIAGNOSI (traiettoria arricchita) ----------------
tpd = traj_params(speeds(1), 1);
[Sg, Cs, rmsc] = diag_regressor(tpd, scale, IDX, 20, T, 651);
ev = sort(eig(Sg), 'descend');
fprintf('--- DIAGNOSI ---\nautovalori Sigma_medio normalizzato (lambda/lmax): %s\n', mat2str(ev.'/ev(1), 2));
fprintf('collinearita'' (|coseno| fra colonne):  DLx-DQx = %.3f   DLy-DQy = %.3f   DLz-DQz = %.3f\n', ...
        abs(Cs(7,10)), abs(Cs(8,11)), abs(Cs(9,12)));
fprintf('energia di colonna: J(x,y,z) = %.3f %.3f %.3f | DQ(p,q,r) = %.3f %.3f %.3f | dF = %.3f\n\n', ...
        rmsc([4 5 6]), rmsc([13 14 15]), rmsc(16));

%% ---------------- Simulazioni ----------------
R = struct();
for si = 1:numel(scenarios)
    pt = make_scenario(scenarios{si}, pn);
    pi_true = rov_pi_nom(pt);
    for wi = 1:numel(speeds)
        fprintf('===== scenario %s, w = %.2f =====\n', scenarios{si}, speeds(wi));
        for ci = 1:size(cfg,1)
            tp = traj_params(speeds(wi), cfg{ci,2});
            if cfg{ci,4}
                [S0, ~, ~] = diag_regressor(tp, scale, IDX, 20, T, 651);
                Gam = gam*inv(S0/max(eig(S0)) + eps_p*eye(numel(IDX)));
            else
                Gam = gam*eye(numel(IDX));
            end
            th0 = pin(IDX)./scale(IDX);
            opt = odeset('RelTol',1e-6,'AbsTol',1e-8);
            tic;
            [t, X] = ode45(@(t,x) rhs_craig(t,x,pt,pin,scale,IDX,tp,wn,Gam,P21,P22,cfg{ci,3},lb), ...
                           tt, [traj_ref(0,tp); zeros(6,1); th0], opt);
            E = zeros(numel(t),6);
            for k = 1:numel(t), E(k,:) = (traj_ref(t(k),tp) - X(k,1:6).').'; end
            th  = X(:,13:end).*scale(IDX).';
            err = (th - pi_true(IDX).')./scale(IDX).';
            h = t >= 0.6*T;
            fprintf('%-17s e_pos rms=%.1e | e_ang rms=%.1e | |pi~|=%.3f | DL=%.2f DQtr=%.2f ang=%.3f meff=%.2f (%.0fs)\n', ...
                cfg{ci,1}, sqrt(mean(E(h,1:3).^2,'all')), sqrt(mean(E(h,4:6).^2,'all')), norm(err(end,:)), ...
                norm(err(end,7:9)), norm(err(end,10:12)), norm(err(end,[4 5 6 13 14 15])), norm(err(end,1:3)), toc);
            R.(scenarios{si}).(sprintf('c%d',ci)) = struct('t',t,'E',E,'th',th,'err',err,'pi_true',pi_true);
        end
        fprintf('\n');
    end
end

%% ---------------- Grafici ----------------
for si = 1:numel(scenarios)
    r = R.(scenarios{si});
    figure('Name', ['Craig - ' scenarios{si}], 'Color','w');
    subplot(2,1,1);
    for ci = 1:size(cfg,1)
        semilogy(r.(sprintf('c%d',ci)).t, max(vecnorm(r.(sprintf('c%d',ci)).E(:,1:3),2,2),1e-9), 'LineWidth',1.2); hold on;
    end
    grid on; xlabel('t [s]'); ylabel('||e_{pos}|| [m]'); legend(cfg(:,1),'Location','best');
    title(['Errore di posizione - ' scenarios{si}]);
    subplot(2,1,2);
    for ci = 2:size(cfg,1)
        semilogy(r.(sprintf('c%d',ci)).t, max(vecnorm(r.(sprintf('c%d',ci)).err,2,2),1e-6), 'LineWidth',1.2); hold on;
    end
    grid on; xlabel('t [s]'); ylabel('||\pi~|| normalizzato'); legend(cfg(2:end,1),'Location','best');
    title('Errore di stima dei parametri');
    if ~strcmp(scenarios{si}, 'nominal')
        figure('Name', ['Stime RICCA - ' scenarios{si}], 'Color','w');
        a = r.c4; b = r.c5;                         % RICCA gamma*I  vs  RICCA+prec
        for j = 1:numel(IDX)
            subplot(4,4,j);
            plot(a.t, a.th(:,j), 'LineWidth',1.1); hold on; plot(b.t, b.th(:,j), 'LineWidth',1.1);
            yline(a.pi_true(IDX(j)), 'k--'); grid on; title(names_idx{j}); xlim([0 T]);
        end
        sgtitle(['Stime: gamma*I (blu), precondizionato (arancio), vero (nero) - ' scenarios{si}]);
    end
end

%% ================== funzioni locali ==================
function pt = make_scenario(name, pn)
    pt = pn;
    switch name
        case 'nominal'      % nessuna incertezza
        case 'payload'      % payload 1.5 kg: massa e peso (spinta invariata)
            pt.m = pn.m + 1.5;  pt.W = pn.W + 1.5*9.81;
        case 'drag'         % attrito +50%, massa aggiunta -20%
            pt.DL = 1.5*pn.DL;  pt.DNL = 1.5*pn.DNL;  pt.MA = 0.8*pn.MA;
        otherwise
            error('scenario sconosciuto');
    end
end

function [S, Cs, rmsc] = diag_regressor(tp, scale, IDX, t0, t1, n)
    % Sigma medio normalizzato, coseni fra colonne, energia di colonna lungo il riferimento
    ts = linspace(t0, t1, n);  S = zeros(numel(IDX));  Yall = zeros(6*n, numel(IDX));
    for k = 1:n
        [qr, dqr, ddqr] = traj_ref(ts(k), tp);
        Y = rov_regressor(qr, dqr, dqr, ddqr);
        Y = Y(:,IDX).*scale(IDX).';
        S = S + (Y.'*Y)/n;  Yall(6*(k-1)+(1:6),:) = Y;
    end
    nr = vecnorm(Yall,2,1);
    Cs = (Yall.'*Yall)./(nr.'*nr);
    rmsc = nr/sqrt(size(Yall,1));
end

function dx = rhs_craig(t, x, pt, pin, scale, IDX, tp, wn, Gam, P21, P22, adapt, lb)
    q = x(1:6);  qd = x(7:12);  th = x(13:end);
    pih = pin;  pih(IDX) = th.*scale(IDX);
    [qr, dqr, ddqr] = traj_ref(t, tp);
    e = qr - q;  ed = dqr - qd;
    ac = ddqr + 2*wn*ed + wn^2*e;
    tq = rov_regressor(q, qd, qd, ac)*pih;
    [Rm, Tm] = kin_maps(q);  Lam = blkdiag(Rm.', Tm);
    f = pt.Tpinv*(Lam.'\tq);
    f = max(min(f, pt.fmax), -pt.fmax);
    [Mt, Ct, Dt, Gt, Lt] = rov_dyn_terms(q, qd, pt);
    qdd = Mt\(Lt.'*(pt.T*f) - (Ct + Dt)*qd - Gt);
    if adapt
        Mh = Lam.'*diag(max(pih(1:6), lb))*Lam;
        Yn = rov_regressor(q, qd, qd, qdd);
        Yn = Yn(:,IDX).*scale(IDX).';
        dth = Gam*(Yn.'*(Mh.'\(P21*e + P22*ed)));
        d6 = dth(1:6);
        d6((th(1:6).*scale(1:6) <= lb) & (d6 < 0)) = 0;
        dth(1:6) = d6;
    else
        dth = zeros(numel(IDX),1);
    end
    dx = [qd; qdd; dth];
end