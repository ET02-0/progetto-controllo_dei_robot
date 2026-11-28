% RUN_ROBUSTNESS  Step 5: limiti e robustezza dei controllori adattivi (Craig, Li-Slotine, backstepping)
% Richiede: params_rov, kin_maps, rov_dyn_terms, rov_regressor, rov_pi_nom, traj_ref, traj_params
%
% Integratore RK4 a passo fisso (dt = 0.02 s): serve per il rumore, che viene campionato a ogni passo
% (tenuto costante nel passo). Il simulatore e' stato validato contro ode45 senza rumore (stessi
% risultati di run_sl_bs.m: SL gI e_pos 1.7e-4 / |pi~| 0.322; Craig gI 4.5e-3 / 0.560).
%
% TRE PROVE, scelte per rompere le idealizzazioni dichiarate finora:
%  A) RUMORE DI MISURA su q (1 cm, 0.005 rad), qd (1 cm/s, 1 cm/s) e qdd (0.05 m/s^2, 0.2 rad/s^2),
%     scenario "drag" (attrito +50%, massa aggiunta -20%).
%  B) CORRENTE MARINA costante vc = [0.15; 0.10; 0] m/s (mondo): l'attrito dipende dalla velocita'
%     relativa all'acqua. E' un disturbo FUORI dalla classe di modelli; parametri esatti, nessun rumore.
%     (Semplificazione: solo l'attrito usa la velocita' relativa; Coriolis e massa aggiunta no.)
%  C) PAYLOAD FUORI CENTRO: 1.5 kg a r = [0.10 0.05 -0.05] m -> COM spostato, inerzie ruotate/accoppiate.
%     Errore STRUTTURALE: il regressore assume COM sull'origine. Si confronta il caso in cui il momento
%     idrostatico w e' noto (16 parametri) con quello in cui e' incognito (19 parametri).
%
% GUADAGNI: gI = g*I (parametri normalizzati sul nominale); "prec" = vecchio precondizionamento
%           Gam = g*(S/lmax + 1e-3*I)^-1 (taratura a w=0.10).  Craig g=50; SL/BB g=2 (prec).
%
% VALORI ATTESI (prototipo Python, T=150 s, seed diverso da MATLAB: ordini di grandezza, non cifre):
%  A) rumore:                    e_pos rms | |pi~| finale   (|pi~| iniziale = 1.51)
%     CT nominale                 1.3e-2   | 1.51
%     Craig gI g=50               7.2e-3   | 1.6
%     Craig prec g=50             ~6 m     | ~3e4   <- DIVERGE
%     SL gI g=50                  6.6e-3   | 5.1
%     SL gI g=5                   4.2e-3   | 1.0   (seed 0,1,2: 0.99 0.95 0.98)
%     SL prec g=2                 4.1e-3   | 3.2
%     BB gI g=50                  5.6e-3   | 4.9
%     sweep (opz.): rumore x0.03 / x0.1 / x0.3 / x1 -> |pi~|:  SL g=50: 0.33 0.37 0.74 5.1 ;
%                   SL g=5: 0.49 0.49 0.50 0.99 ; Craig g=50: 0.56 0.57 0.61 1.6
%  B) corrente (|pi~| iniziale = 0):
%     CT nominale 2.6e-2 | 0 ; Craig gI 2.5e-2 | 0.26 ; Craig prec 1.8e-2 | 4.7 ;
%     SL gI 8.1e-3 | 2.8 ; SL prec 6.4e-3 | 7.9 ; BB gI 5.0e-3 | 2.4 ; BB prec 5.0e-3 | 7.0
%  C) payload fuori centro (w vero = [1.47 0.74 -3.06], nominale [0 0 -2.32]):
%     CT nominale e_pos 1.8e-1, e_ang 0.52 | SL 16 par. e_pos 2e-2, e_ang 0.35 |
%     SL 19 par. 1.5e-4 / 5e-4, w stimato ~[1.6 0.9 -2.2] | BB 19: 9e-5 / 4e-4 | Craig 19: 1.2e-3 / 1e-3
%
% DURATA: ~1-2 min per simulazione (Craig piu' lenta). Attiva/disattiva le prove qui sotto.
clear; clc; close all;
run_A = true;  run_B = true;  run_C = true;  run_sweep = false;

%% ---------------- Configurazione comune ----------------
T = 150;  dt = 0.02;  wn = 1.5;  eps_p = 1e-3;  w_orbit = 0.10;
pn  = params_rov();  pin = rov_pi_nom(pn);
scale = abs(pin);  scale(20) = abs(pin(22));  scale(21) = abs(pin(22));  scale(scale==0) = 1;
IDX16 = [1:9, 13:19];  IDX19 = [IDX16, 20:22];
A0 = [0 1; -wn^2 -2*wn];  K = kron(eye(2), A0.') + kron(A0.', eye(2));
P  = reshape(-K\reshape(eye(2),[],1), 2, 2);
cfg0.wn = wn;  cfg0.P21 = P(2,1);  cfg0.P22 = P(2,2);  cfg0.pin = pin;  cfg0.lb = 0.3*pin(1:6);
cfg0.Kd = wn*diag([mean(pin(1:3))*ones(3,1); mean(pin(4:6))*ones(3,1)]);
cfg0.NQ = [0.01*ones(3,1); 0.005*ones(3,1)];
cfg0.NQD = 0.01*ones(6,1);
cfg0.NQDD = [0.05*ones(3,1); 0.2*ones(3,1)];
tp = traj_params(w_orbit, 1);                       % traiettoria arricchita (lenta)
S0 = diag_sigma(tp, scale(IDX16), IDX16, 20, T, 651);
Gprec = @(g) g*inv(S0/max(eig(S0)) + eps_p*eye(16));  % vecchio precondizionamento (sc nominale)
I16 = eye(16);

%% ---------------- A) rumore di misura ----------------
if run_A
    pt = make_scenario('drag', pn);  pit = rov_pi_nom(pt);
    cases = { 'CT nominale',   'CT',    0*I16;
              'Craig gI g=50', 'CRAIG', 50*I16;
              'Craig prec',    'CRAIG', Gprec(50);
              'SL gI g=50',    'SL',    50*I16;
              'SL gI g=5',     'SL',    5*I16;
              'SL prec g=2',   'SL',    Gprec(2);
              'BB gI g=50',    'BB',    50*I16 };
    fprintf('\n===== A) drag + rumore di misura (seed 0), T=%d s =====\n', T);
    for ci = 1:size(cases,1)
        c = cfg0;  c.method = cases{ci,2};  c.IDX = IDX16;  c.sc = scale(IDX16);  c.Gam = cases{ci,3};
        c.pt = pt;  c.vc = [];  c.tp = tp;  c.nscale = 1;
        [tt, E, th] = sim_rk4(c, T, dt, 0);
        report(cases{ci,1}, tt, E, th, pit, c);
    end
    if run_sweep
        fprintf('\n--- sweep sul livello di rumore (|pi~| finale) ---\n');
        for ns = [0.03 0.1 0.3]
            for sc_ = {{'SL gI g=50','SL',50}, {'SL gI g=5','SL',5}, {'Craig gI g=50','CRAIG',50}}
                s = sc_{1};
                c = cfg0;  c.method = s{2};  c.IDX = IDX16;  c.sc = scale(IDX16);  c.Gam = s{3}*I16;
                c.pt = pt;  c.vc = [];  c.tp = tp;  c.nscale = ns;
                [tt, E, th] = sim_rk4(c, T, dt, 0);
                fprintf('x%-5g ', ns); report(s{1}, tt, E, th, pit, c);
            end
        end
    end
end

%% ---------------- B) corrente marina costante ----------------
if run_B
    pt = pn;  pit = rov_pi_nom(pt);
    cases = { 'CT nominale',   'CT',    0*I16;
              'Craig gI g=50', 'CRAIG', 50*I16;
              'Craig prec',    'CRAIG', Gprec(50);
              'SL gI g=50',    'SL',    50*I16;
              'SL prec g=2',   'SL',    Gprec(2);
              'BB gI g=50',    'BB',    50*I16;
              'BB prec g=2',   'BB',    Gprec(2) };
    fprintf('\n===== B) modello esatto + corrente vc=[0.15 0.10 0] m/s, T=%d s =====\n', T);
    for ci = 1:size(cases,1)
        c = cfg0;  c.method = cases{ci,2};  c.IDX = IDX16;  c.sc = scale(IDX16);  c.Gam = cases{ci,3};
        c.pt = pt;  c.vc = [0.15; 0.10; 0];  c.tp = tp;  c.nscale = 0;
        [tt, E, th] = sim_rk4(c, T, dt, 0);
        report(cases{ci,1}, tt, E, th, pit, c);
    end
end

%% ---------------- C) payload fuori centro ----------------
if run_C
    pt = make_offcenter(pn, 1.5, [0.10; 0.05; -0.05]);  pit = rov_pi_nom(pt);
    fprintf('\n===== C) payload 1.5 kg fuori centro: COM = [%.3f %.3f %.3f] m ; w vero = [%.2f %.2f %.2f] N m =====\n', ...
            pt.r_com, pit(20:22));
    cases = { 'CT nominale',               'CT',    IDX16, 0*I16;
              'SL gI g=50, 16 par. (w noto)',   'SL',    IDX16, 50*I16;
              'SL gI g=50, 19 par. (w incog.)', 'SL',    IDX19, 50*eye(19);
              'BB gI g=50, 19 par.',       'BB',    IDX19, 50*eye(19);
              'Craig gI g=50, 19 par.',    'CRAIG', IDX19, 50*eye(19) };
    for ci = 1:size(cases,1)
        c = cfg0;  c.method = cases{ci,2};  c.IDX = cases{ci,3};  c.sc = scale(c.IDX);  c.Gam = cases{ci,4};
        c.pt = pt;  c.vc = [];  c.tp = tp;  c.nscale = 0;
        [tt, E, th] = sim_rk4(c, T, dt, 0);
        h = tt >= 0.6*T;
        fprintf('%-34s e_pos rms=%.1e | e_ang rms=%.1e', cases{ci,1}, sqrt(mean(E(h,1:3).^2,'all')), sqrt(mean(E(h,4:6).^2,'all')));
        if numel(c.IDX) == 19, fprintf(' | w stimato = [%.2f %.2f %.2f]', th(end,17:19)); end
        fprintf('\n');
    end
end

%% ================== funzioni locali ==================
function report(lab, tt, E, th, pit, c)
    h = tt >= 0.6*tt(end);
    err = (th - pit(c.IDX).')./scale_of(c);
    fprintf('%-16s e_pos rms=%.1e | max=%.2e | e_ang rms=%.1e | |pi~|=%.3f | max_t|pi~_i|=%.2f\n', lab, ...
        sqrt(mean(E(h,1:3).^2,'all')), max(abs(E(:,1:3)),[],'all'), sqrt(mean(E(h,4:6).^2,'all')), ...
        norm(err(end,:)), max(abs(err),[],'all'));
end

function s = scale_of(c)
    s = c.sc.';                                       % normalizzazione nominale usata nelle coordinate theta
end

function pt = make_scenario(name, pn)
    pt = pn;
    switch name
        case 'payload', pt.m = pn.m + 1.5;  pt.W = pn.W + 1.5*9.81;
        case 'drag',    pt.DL = 1.5*pn.DL;  pt.DNL = 1.5*pn.DNL;  pt.MA = 0.8*pn.MA;
        otherwise, error('scenario sconosciuto');
    end
end

function pt = make_offcenter(pn, mp, rp)
    % massa puntiforme mp in rp (body frame, origine = COM originale): nuovo COM e inerzia attorno ad esso
    pt = pn;  M = pn.m + mp;  rc = mp*rp/M;
    I0 = pn.I + mp*((rp.'*rp)*eye(3) - rp*rp.');        % inerzia attorno all'origine
    pt.I = I0 - M*((rc.'*rc)*eye(3) - rc*rc.');         % inerzia attorno al nuovo COM
    pt.m = M;  pt.r_com = rc;  pt.W = M*9.81;
end

function S = diag_sigma(tp, scI, IDX, t0, t1, n)
    ts = linspace(t0, t1, n);  S = zeros(numel(IDX));
    for k = 1:n
        [qr, dqr, ddqr] = traj_ref(ts(k), tp);
        Y = rov_regressor(qr, dqr, dqr, ddqr);
        Y = Y(:,IDX).*scI(:).';
        S = S + (Y.'*Y)/n;
    end
end

function qdd = plant_acc(q, qd, tau_nu, pt, vc)
    [M, C, D, G, Lam] = rov_dyn_terms(q, qd, pt);
    if isempty(vc)
        drag = D*qd;
    else
        Rm = kin_maps(q);
        nur = Lam*qd;  nur(1:3) = nur(1:3) - Rm.'*vc;     % velocita' relativa all'acqua
        drag = Lam.'*((pt.DL + pt.DNL*diag(abs(nur)))*nur);
    end
    qdd = M\(Lam.'*tau_nu - C*qd - drag - G);
end

function [tt, E, th] = sim_rk4(c, T, dt, ~)
    rng(0);                                              % stesso rumore per tutti i controllori
    N = round(T/dt);  nth = numel(c.IDX);
    x = [traj_ref(0, c.tp); zeros(6,1); c.pin(c.IDX)./c.sc(:)];
    nrec = floor((N-1)/10) + 1;  R = zeros(nrec, 1 + numel(x));  ir = 0;
    for k = 0:N-1
        t = k*dt;
        nz.q = c.nscale*c.NQ.*randn(6,1);  nz.qd = c.nscale*c.NQD.*randn(6,1);  nz.qdd = c.nscale*c.NQDD.*randn(6,1);
        k1 = deriv(t, x, nz, c);          k2 = deriv(t+dt/2, x+dt/2*k1, nz, c);
        k3 = deriv(t+dt/2, x+dt/2*k2, nz, c);  k4 = deriv(t+dt, x+dt*k3, nz, c);
        x = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
        if mod(k,10) == 0, ir = ir + 1;  R(ir,:) = [t+dt; x].'; end
    end
    R = R(1:ir,:);  tt = R(:,1);
    E = zeros(ir,6);
    for i = 1:ir, E(i,:) = (traj_ref(tt(i), c.tp) - R(i,2:7).').'; end
    th = R(:,14:13+nth).*c.sc(:).';
end

function dx = deriv(t, x, nz, c)
    q = x(1:6);  qd = x(7:12);  th = x(13:end);
    pih = c.pin;  pih(c.IDX) = th.*c.sc(:);
    qm = q + nz.q;  qdm = qd + nz.qd;                      % misure rumorose
    [qr, dqr, ddqr] = traj_ref(t, c.tp);
    e = qr - qm;  ed = dqr - qdm;
    [Rm, Tm] = kin_maps(qm);  Lm = blkdiag(Rm.', Tm);
    dth = zeros(numel(c.IDX),1);
    switch c.method
        case {'CT', 'CRAIG'}
            ac = ddqr + 2*c.wn*ed + c.wn^2*e;
            tq = rov_regressor(qm, qdm, qdm, ac)*pih;
        case {'SL', 'BB'}
            qdr = dqr + c.wn*e;  qddr = ddqr + c.wn*ed;  s = qdr - qdm;
            Y  = rov_regressor(qm, qdm, qdr, qddr);
            tq = Y*pih + c.Kd*s;
            if strcmp(c.method, 'BB'), tq = tq + c.wn*c.Kd*e; end
            dth = c.Gam*((Y(:,c.IDX).*c.sc(:).').'*s);
    end
    f = c.pt.Tpinv*(Lm.'\tq);
    f = max(min(f, c.pt.fmax), -c.pt.fmax);
    qdd = plant_acc(q, qd, c.pt.T*f, c.pt, c.vc);
    if strcmp(c.method, 'CRAIG')
        [Rt, Tt] = kin_maps(q);  Lt = blkdiag(Rt.', Tt);
        Mh = Lt.'*diag(max(pih(1:6), c.lb))*Lt;
        Yq = rov_regressor(qm, qdm, qdm, qdd + nz.qdd);     % qdd misurata (rumorosa)
        dth = c.Gam*((Yq(:,c.IDX).*c.sc(:).').'*(Mh.'\(c.P21*e + c.P22*ed)));
        d6 = dth(1:6);
        d6((th(1:6).*c.sc(1:6) <= c.lb) & (d6 < 0)) = 0;
        dth(1:6) = d6;
    end
    dx = [qd; qdd; dth];
end