% RUN_KINEMATIC  Controllo puramente cinematico (CLIK) del riferimento, senza dinamica
% Richiede: traj_ref, traj_params
%
% Impianto ideale: si comanda direttamente la velocita' (1o ordine) o l'accelerazione
% (2o ordine) di q. Non entrano massa aggiunta, attrito, propulsori ne' saturazioni.
%
%  CLIK 1o ordine:  dq = dq_r + K e            ->  de = -K e
%  CLIK 2o ordine:  ddq = ddq_r + Kd ed + Kp e ->  dde + Kd de + Kp e = 0
%
% Soluzioni analitiche (con e(0)=off, ed(0)=0, Kp = wn^2, Kd = 2 wn):
%  1o ordine: e(t) = off*exp(-K t)
%  2o ordine: e(t) = off*(1 + wn t)*exp(-wn t)
clear; clc; close all;
tp  = traj_params(0.10, 1);
K   = 1.5;  wn = 1.5;
off = [0.5; -0.4; 0.3; 0.2; -0.15; 0.3];     % errore iniziale e(0) = q_r - q
T   = 10;  tt = (0:0.01:T).';
opt = odeset('RelTol',1e-10,'AbsTol',1e-12);

[qr0, dqr0] = traj_ref(0, tp);
q0 = qr0 - off;

% ---- 1o ordine ----
[t, X1] = ode45(@(t,q) clik1(t,q,tp,K), tt, q0, opt);
E1 = zeros(numel(t),6);
for k = 1:numel(t), E1(k,:) = (traj_ref(t(k),tp) - X1(k,:).').'; end
E1_an = exp(-K*t) * off.';

% ---- 2o ordine ----
[t, X2] = ode45(@(t,x) clik2(t,x,tp,wn), tt, [q0; dqr0], opt);   % parte con velocita' del riferimento
E2 = zeros(numel(t),6);
for k = 1:numel(t), E2(k,:) = (traj_ref(t(k),tp) - X2(k,1:6).').'; end
E2_an = ((1 + wn*t).*exp(-wn*t)) * off.';

fprintf('CLIK 1o ordine: max |e - e_analitico| = %.2e\n', max(abs(E1 - E1_an), [], 'all'));
fprintf('CLIK 2o ordine: max |e - e_analitico| = %.2e\n', max(abs(E2 - E2_an), [], 'all'));
fprintf('Errore a t=%g s:  1o ordine = %.2e,  2o ordine = %.2e (norma)\n', T, norm(E1(end,:)), norm(E2(end,:)));

figure('Name','CLIK cinematico','Color','w');
semilogy(t, vecnorm(E1,2,2), 'LineWidth',1.5); hold on;
semilogy(t, vecnorm(E2,2,2), 'LineWidth',1.5);
semilogy(t, vecnorm(E1_an,2,2), 'k--'); semilogy(t, vecnorm(E2_an,2,2), 'k:');
grid on; xlabel('t [s]'); ylabel('||e|| [-]');
legend('1o ordine','2o ordine','analitico 1o','analitico 2o','Location','best');
title('Errore di inseguimento, controllo cinematico puro');

%% ---- funzioni locali ----
function dq = clik1(t, q, tp, K)
[qr, dqr] = traj_ref(t, tp);
dq = dqr + K*(qr - q);
end
function dx = clik2(t, x, tp, wn)
q = x(1:6); dq = x(7:12);
[qr, dqr, ddqr] = traj_ref(t, tp);
ddq = ddqr + 2*wn*(dqr - dq) + wn^2*(qr - q);
dx = [dq; ddq];
end