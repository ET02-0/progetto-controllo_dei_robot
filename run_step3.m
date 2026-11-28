% RUN_STEP3  Primo anello chiuso: PD, PD+G e coppia calcolata (CT) sul BlueROV2 Heavy
% Richiede: params_rov, kin_maps, rov_dyn_terms, traj_ref, traj_params
%
% Il CONTROLLORE usa sempre il modello nominale pn.
% L'IMPIANTO (veicolo "vero") puo' essere diverso: payload, attrito, massa aggiunta.
% Allocazione sugli 8 propulsori con saturazione a +-fmax.
%
% Durata: circa 1-3 minuti (ode45 con modello pieno, 10 simulazioni).
clear; clc; close all;
pn = params_rov();                                       % nominale (controllore)
pl = pn; pl.m = pn.m + 1.5; pl.W = pn.W + 1.5*9.81;      % payload 1.5 kg (peso pieno in acqua)
pd = pn; pd.DL = 1.5*pn.DL; pd.DNL = 1.5*pn.DNL; pd.MA = 0.8*pn.MA;  % drag +50%, MA -20%

cases = { 'PD senza G, modello esatto',  'PD',  pn;
    'PD + comp. G, modello esatto','PDG', pn;
    'CT, modello esatto',          'CT',  pn;
    'CT, payload +1.5 kg',         'CT',  pl;
    'CT, drag x1.5 / MA x0.8',     'CT',  pd };
speeds = [0.10, 0.40];  names = {'LENTA (0.2 m/s)', 'VELOCE (0.8 m/s)'};
T = 60;  wn = 1.5;                                       % durata [s], banda anello [rad/s]
tt = (0:0.1:T).';
res = cell(numel(speeds), size(cases,1));

for s = 1:numel(speeds)
    tp = traj_params(speeds(s), 1);
    fprintf('\n==== %s ====\n', names{s});
    for c = 1:size(cases,1)
        [t, X] = sim_case(cases{c,2}, pn, cases{c,3}, tp, tt, wn);
        E = zeros(numel(t), 6);
        for k = 1:numel(t), E(k,:) = (traj_ref(t(k), tp) - X(k,1:6).').'; end
        h = t >= T/2;
        fprintf('%-30s pos: max=%.3e m  rms=%.3e | ang: max=%.3e rad  rms=%.3e\n', cases{c,1}, ...
            max(abs(E(:,1:3)),[],'all'), sqrt(mean(E(h,1:3).^2,'all')), ...
            max(abs(E(:,4:6)),[],'all'), sqrt(mean(E(h,4:6).^2,'all')));
        res{s,c} = struct('t',t,'X',X,'E',E);
    end
end

%% ---- Grafici ----
for s = 1:numel(speeds)
    figure('Name', ['Errore di posizione - ' names{s}], 'Color','w');
    for c = 1:size(cases,1)
        semilogy(res{s,c}.t, max(vecnorm(res{s,c}.E(:,1:3),2,2), 1e-9), 'LineWidth',1.4); hold on;
    end
    grid on; xlabel('t [s]'); ylabel('||e_{pos}|| [m]'); title(['Errore di posizione - ' names{s}]);
    legend(cases(:,1), 'Location','best');
end
figure('Name','Traiettoria (CT esatto, veloce)','Color','w');
X = res{2,3}.X; plot3(X(:,1),X(:,2),X(:,3),'LineWidth',1.5); hold on;
[cx,cy,cz] = cylinder(0.5, 30); surf(cx, cy, -6 + 5*cz, 'FaceAlpha',0.3, 'EdgeColor','none');
axis equal; grid on; xlabel('x'); ylabel('y'); zlabel('z'); title('Ispezione elicoidale del pilone');

%% ================== funzioni locali ==================
function [t, X] = sim_case(ctrl, pc, pt, tp, tt, wn)
q0 = traj_ref(0, tp);  dq0 = zeros(6,1);             % parte da fermo sul riferimento
opt = odeset('RelTol',1e-7,'AbsTol',1e-9);
[t, X] = ode45(@(t,x) rhs(t,x,ctrl,pc,pt,tp,wn), tt, [q0; dq0], opt);
end

function dx = rhs(t, x, ctrl, pc, pt, tp, wn)
q = x(1:6); qd = x(7:12);
[qr, dqr, ddqr] = traj_ref(t, tp);
e = qr - q;  ed = dqr - qd;
Kp = wn^2;   Kd = 2*wn;
[M, C, D, G, Lam] = rov_dyn_terms(q, qd, pc);        % modello del controllore
switch ctrl
    case 'PD'                                         % PD ai giunti, nessuna compensazione
        M0 = rov_dyn_terms(qr, zeros(6,1), pc);
        tq = M0*(Kp*e + Kd*ed);
    case 'PDG'                                        % PD + compensazione di G(q)
        M0 = rov_dyn_terms(qr, zeros(6,1), pc);
        tq = M0*(Kp*e + Kd*ed) + G;
    case 'CT'                                         % coppia calcolata (linearizzazione esatta)
        tq = M*(ddqr + Kd*ed + Kp*e) + C*qd + D*qd + G;
end
tau_nu = Lam.' \ tq;                                  % da coordinate q a wrench nel body frame
f = pc.Tpinv * tau_nu;                                % allocazione su 8 propulsori
f = max(min(f, pc.fmax), -pc.fmax);                   % saturazione
tau_nu = pt.T * f;                                    % wrench realmente applicato
[Mt, Ct, Dt, Gt, Lt] = rov_dyn_terms(q, qd, pt);      % impianto "vero"
qdd = Mt \ (Lt.'*tau_nu - (Ct + Dt)*qd - Gt);
dx = [qd; qdd];
end