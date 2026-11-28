% RUN_SL_BS  Step 4c: Li-Slotine e backstepping adattivo (appunti 4.2.2-4.2.3), a confronto con Craig
% Richiede: params_rov, kin_maps, rov_dyn_terms, rov_regressor, rov_pi_nom, traj_ref, traj_params
%
% DEFINIZIONI (task = q, Jacobiano = I):
%     velocita' di riferimento:      qdr  = dq_d  + Lam*e
%     accelerazione di riferimento:  qddr = ddq_d + Lam*ed      (ed = dq_d - qd: niente q'' misurata)
%     errore filtrato:               s    = qdr - qd = ed + Lam*e
%
% LI-SLOTINE:   tau_q = Y(q, qd, qdr, qddr)*pi_hat + Kd*s
% BACKSTEPPING: tau_q = Y(q, qd, qdr, qddr)*pi_hat + Kd*s + Ke*e        (termine J'e della (4.17))
% ADATTAMENTO:  d(theta_hat)/dt = Gam * Yn' * s                           (4.19)
%
%   * NON serve l'accelerazione misurata (qddr dipende solo da riferimento ed errori);
%   * NON serve M^(-1), quindi niente proiezione sulle inerzie;
%   * lo stesso regressore serve per controllo e adattamento: meta' del costo di Craig.
%
%   Guadagni: Lam = wn; Kd = wn*diag(mbar,mbar,mbar,Jbar,Jbar,Jbar);  Ke = Lam*Kd.
%   (nel testo Ke = I; qui un peso Ke SDP per coerenza dimensionale:
%    W = 1/2 e'Ke e + 1/2 s'Ms + 1/2 pi~'R pi~  ->  Wdot = -e'Ke Lam e - s'Kd s)
%   Con wn = 1.5 e Kd = wn*M_medio i poli dell'errore coincidono con quelli della CT.
%
% GUADAGNI DI ADATTAMENTO (parametri normalizzati sul valore nominale):
%   "gI"   : Gam = g*I      con g = 50
%   "prec" : Gam = g*(S/lmax + eps*I)^(-1),  S = media di Yn'Yn lungo il riferimento
%            Craig: g = 50.  SL e BB: g = 2  (la legge usa s, non P21 e + P22 ed: a parita'
%            di g il guadagno efficace e' molto piu' alto, e con g = 50 le stime derivano).
%            g e eps sono TARATI in simulazione (scansione su drag e verifica su payload).
%
% VALORI ATTESI (prototipo Python; w = 0.10, T = 150 s; traiettoria RICCA salvo diversa nota):
%                      payload                  drag
%                  e_pos rms | |pi~|       e_pos rms | |pi~|
%   CT nominale       1.5e-1 | 4.35          1.3e-2 | ~1.5
%   Craig gI          9.1e-4 | 0.151         4.5e-3 | 0.560
%   Craig prec        4.6e-4 | 0.072         3.7e-5 | 0.022
%   SL gI             1.1e-4 | 0.223         1.7e-4 | 0.322
%   SL prec           1.2e-5 | 0.001         2.2e-6 | 0.000
%   BB gI             6.8e-5 | 0.207         1.4e-4 | 0.312
%   BB prec           3.6e-6 | 0.001         6.9e-7 | 0.000
%   SL BASE gI          n.d. | n.d.          6.1e-5 | 1.238   (traiettoria semplice)
%   SL BASE prec        n.d. | n.d.          1.0e-4 | 2.307   <- senza eccitazione il prec. peggiora
%
% LIMITI / ONESTA':
%   - impianto e controllore stanno nella stessa classe di modelli; niente rumore; q misurata esatta;
%   - g ed eps tarati sugli stessi scenari usati per la valutazione;
%   - il precondizionamento usa la traiettoria pianificata e amplifica le direzioni deboli;
%     nei transitori le stime possono essere non fisiche (attriti negativi): serve proiezione.
%
% DURATA: alcuni minuti per scenario (9 simulazioni).
clear; clc; close all;

%% ---------------- Configurazione ----------------
scenarios = {'payload', 'drag'};
w_orbit = 0.10;  T = 150;  wn = 1.5;  eps_p = 1e-3;
IDX = [1:9, 13:19];                             % 16 parametri incogniti: meff(6), DLxyz(3), DQ(6), dF
pn  = params_rov();  pin = rov_pi_nom(pn);
scale = abs(pin);  scale(20) = abs(pin(22));  scale(21) = abs(pin(22));  scale(scale==0) = 1;
lb  = 0.3*pin(1:6);
A0 = [0 1; -wn^2 -2*wn];  K = kron(eye(2), A0.') + kron(A0.', eye(2));
P  = reshape(-K\reshape(eye(2),[],1), 2, 2);  P21 = P(2,1);  P22 = P(2,2);   % solo Craig
Kd = wn*diag([mean(pin(1:3))*ones(3,1); mean(pin(4:6))*ones(3,1)]);
tt = (0:0.2:T).';
names_idx = {'mx','my','mz','Jx','Jy','Jz','DLx','DLy','DLz','DQx','DQy','DQz','DQp','DQq','DQr','dF'};

% etichetta, metodo, traiettoria (0 semplice / 1 arricchita), precondizionato, g
cfg = { 'CT nominale',  'CT',    1, 0,  0;
        'Craig gI',     'CRAIG', 1, 0, 50;
        'Craig prec',   'CRAIG', 1, 1, 50;
        'SL gI',        'SL',    1, 0, 50;
        'SL prec',      'SL',    1, 1,  2;
        'BB gI',        'BB',    1, 0, 50;
        'BB prec',      'BB',    1, 1,  2;
        'SL BASE gI',   'SL',    0, 0, 50;
        'SL BASE prec', 'SL',    0, 1,  2 };

%% ---------------- Simulazioni ----------------
R = struct();
for si = 1:numel(scenarios)
    pt = make_scenario(scenarios{si}, pn);
    pi_true = rov_pi_nom(pt);
    fprintf('\n===== scenario %s, w = %.2f =====\n', scenarios{si}, w_orbit);
    for ci = 1:size(cfg,1)
        method = cfg{ci,2};
        tp = traj_params(w_orbit, cfg{ci,3});
        if cfg{ci,4}
            S0 = diag_sigma(tp, scale, IDX, 20, T, 651);
            Gam = cfg{ci,5}*inv(S0/max(eig(S0)) + eps_p*eye(numel(IDX)));
        else
            Gam = cfg{ci,5}*eye(numel(IDX));
        end
        th0 = pin(IDX)./scale(IDX);
        opt = odeset('RelTol',1e-6,'AbsTol',1e-8);
        tic;
        [t, X] = ode45(@(t,x) rhs_all(t,x,method,pt,pin,scale,IDX,tp,wn,Gam,P21,P22,lb,Kd), ...
                       tt, [traj_ref(0,tp); zeros(6,1); th0], opt);
        E = zeros(numel(t),6);
        for k = 1:numel(t), E(k,:) = (traj_ref(t(k),tp) - X(k,1:6).').'; end
        th  = X(:,13:end).*scale(IDX).';
        err = (th - pi_true(IDX).')./scale(IDX).';
        h = t >= 0.6*T;
        fprintf('%-13s e_pos rms=%.1e | e_ang rms=%.1e | |pi~|=%.3f | DL=%.2f DQtr=%.2f ang=%.3f meff=%.2f (%.0fs)\n', ...
            cfg{ci,1}, sqrt(mean(E(h,1:3).^2,'all')), sqrt(mean(E(h,4:6).^2,'all')), norm(err(end,:)), ...
            norm(err(end,7:9)), norm(err(end,10:12)), norm(err(end,[4 5 6 13 14 15])), norm(err(end,1:3)), toc);
        R.(scenarios{si}).(sprintf('c%d',ci)) = struct('t',t,'E',E,'th',th,'err',err,'pi_true',pi_true);
    end
end


%% ---------------- Grafici ----------------
for si = 1:numel(scenarios)
    r = R.(scenarios{si});

    % Confronto errori e stime
    figure('Name', ['Confronto - ' scenarios{si}], 'Color','w');

    subplot(2,1,1);
    for ci = [1 2 3 4 5 6 7]
        semilogy(r.(sprintf('c%d',ci)).t, ...
            max(vecnorm(r.(sprintf('c%d',ci)).E(:,1:3),2,2),1e-9), ...
            'LineWidth',1.1);
        hold on;
    end
    grid on;
    xlabel('t [s]');
    ylabel('||e_{pos}|| [m]');
    legend(cfg([1 2 3 4 5 6 7],1),'Location','best');
    title(['Errore di posizione - ' scenarios{si}]);

    subplot(2,1,2);
    for ci = [2 3 4 5 6 7]
        semilogy(r.(sprintf('c%d',ci)).t, ...
            max(vecnorm(r.(sprintf('c%d',ci)).err,2,2),1e-6), ...
            'LineWidth',1.1);
        hold on;
    end
    grid on;
    xlabel('t [s]');
    ylabel('||\pi~|| normalizzato');
    legend(cfg([2 3 4 5 6 7],1),'Location','best');
    title('Errore di stima dei parametri');

    % Confronto delle stime dei singoli parametri
    if ~strcmp(scenarios{si}, 'nominal')
        % --- una figura per metodo: gamma*I (blu) vs precondizionato (arancio) ---
        pairs = {4, 5, 'SL'; 6, 7, 'BB'};
        for pp = 1:size(pairs,1)
            a = r.(sprintf('c%d', pairs{pp,1}));
            b = r.(sprintf('c%d', pairs{pp,2}));
            figure('Name', ['Stime ' pairs{pp,3} ' - ' scenarios{si}], 'Color','w');
            for j = 1:numel(IDX)
                subplot(4,4,j);
                plot(a.t, a.th(:,j), 'LineWidth',1.1); hold on;
                plot(b.t, b.th(:,j), 'LineWidth',1.1);
                yline(a.pi_true(IDX(j)), 'k--');
                grid on; title(names_idx{j}); xlim([0 T]);
            end
            sgtitle(['Stime ' pairs{pp,3} ': \gamma I (blu), precondizionato (arancio), vero (nero) - ' scenarios{si}]);
        end

        % --- confronto fra i tre metodi con guadagno precondizionato ---
        figure('Name', ['Stime precondizionate - ' scenarios{si}], 'Color','w');
        c3 = r.c3;  c5 = r.c5;  c7 = r.c7;          % Craig, SL, BB
        for j = 1:numel(IDX)
            subplot(4,4,j);
            plot(c3.t, c3.th(:,j), 'LineWidth',1.1); hold on;
            plot(c5.t, c5.th(:,j), 'LineWidth',1.1);
            plot(c7.t, c7.th(:,j), 'LineWidth',1.1);
            yline(c3.pi_true(IDX(j)), 'k--');
            grid on; title(names_idx{j}); xlim([0 T]);
        end
        sgtitle(['Stime precondizionate: Craig, SL, BB, vero (nero) - ' scenarios{si}]);
        legend('Craig','SL','BB','Location','best');
    end
end


%% ================== funzioni locali ==================
function pt = make_scenario(name, pn)
    pt = pn;
    switch name
        case 'payload', pt.m = pn.m + 1.5;  pt.W = pn.W + 1.5*9.81;
        case 'drag',    pt.DL = 1.5*pn.DL;  pt.DNL = 1.5*pn.DNL;  pt.MA = 0.8*pn.MA;
        otherwise, error('scenario sconosciuto');
    end
end

function S = diag_sigma(tp, scale, IDX, t0, t1, n)
    % Sigma medio normalizzato lungo il riferimento (Y valutato su q_d, dq_d, dq_d, ddq_d)
    ts = linspace(t0, t1, n);  S = zeros(numel(IDX));
    for k = 1:n
        [qr, dqr, ddqr] = traj_ref(ts(k), tp);
        Y = rov_regressor(qr, dqr, dqr, ddqr);
        Y = Y(:,IDX).*scale(IDX).';
        S = S + (Y.'*Y)/n;
    end
end

function dx = rhs_all(t, x, method, pt, pin, scale, IDX, tp, wn, Gam, P21, P22, lb, Kd)
    q = x(1:6);  qd = x(7:12);  th = x(13:end);
    pih = pin;  pih(IDX) = th.*scale(IDX);
    [qr, dqr, ddqr] = traj_ref(t, tp);
    e = qr - q;  ed = dqr - qd;
    [Rm, Tm] = kin_maps(q);  Lam = blkdiag(Rm.', Tm);
    dth = zeros(numel(IDX),1);
    switch method
        case {'CT', 'CRAIG'}
            ac = ddqr + 2*wn*ed + wn^2*e;
            tq = rov_regressor(q, qd, qd, ac)*pih;
        case {'SL', 'BB'}
            qdr  = dqr + wn*e;   qddr = ddqr + wn*ed;   s = qdr - qd;
            Y  = rov_regressor(q, qd, qdr, qddr);
            tq = Y*pih + Kd*s;
            if strcmp(method, 'BB'), tq = tq + wn*Kd*e; end
            Yn = Y(:,IDX).*scale(IDX).';
            dth = Gam*(Yn.'*s);                              % (4.19): nessuna q'' e nessuna M^-1
    end
    f = pt.Tpinv*(Lam.'\tq);
    f = max(min(f, pt.fmax), -pt.fmax);
    [Mt, Ct, Dt, Gt, Lt] = rov_dyn_terms(q, qd, pt);
    qdd = Mt\(Lt.'*(pt.T*f) - (Ct + Dt)*qd - Gt);
    if strcmp(method, 'CRAIG')
        Mh = Lam.'*diag(max(pih(1:6), lb))*Lam;
        Yq = rov_regressor(q, qd, qd, qdd);                  % Craig: serve qdd misurata
        Yn = Yq(:,IDX).*scale(IDX).';
        dth = Gam*(Yn.'*(Mh.'\(P21*e + P22*ed)));
        d6 = dth(1:6);
        d6((th(1:6).*scale(1:6) <= lb) & (d6 < 0)) = 0;
        dth(1:6) = d6;
    end
    dx = [qd; qdd; dth];
end