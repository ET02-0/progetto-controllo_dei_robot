% TEST_MODEL  Step 2: validazione del modello del BlueROV2 Heavy in coordinate di Eulero
% Richiede: params_rov.m, kin_maps.m, rov_dyn_terms.m   (p.B = 1.03*p.W)
clear; clc;
p = params_rov();
fprintf('Verifica con p.B/p.W = %.3f (atteso 1.030)\n\n', p.B/p.W);

%% ---------- A) Valori di riferimento (da prototipo Python indipendente) ----------
q  = [1; -2; -3; 0.3; -0.4; 0.8];
qd = [0.2; -0.1; 0.3; 0.5; -0.4; 0.6];
[M, C, D, G] = rov_dyn_terms(q, qd, p);

ref.Mdiag = [21.23927 21.47471 24.55602 0.36 0.36223 0.45991];
ref.Cqd   = [0.96612 -0.64027 -0.49384 -0.01344 -0.38239 -0.26443];
ref.G     = [0 0 -3.38445 0.63257 -0.86458 0];
ref.Dqd   = [1.5014 -2.15303 4.52978 1.11955 -0.4093 1.29352];
disp('--- A) Confronto con riferimento (max |diff|) ---');
fprintf('diag(M): %.2e\n', max(abs(diag(M).' - ref.Mdiag)));
fprintf('C*qd   : %.2e\n', max(abs((C*qd).' - ref.Cqd)));
fprintf('G      : %.2e\n', max(abs(G.' - ref.G)));
fprintf('D*qd   : %.2e\n', max(abs((D*qd).' - ref.Dqd)));

%% ---------- B) Proprieta' strutturali ----------
disp('--- B) Proprieta'' strutturali ---');
h = 1e-6;
fprintf('M simmetrica       : %.2e\n', norm(M - M.', 'fro'));
fprintf('min autovalore M   : %.4f (deve essere > 0)\n', min(eig(M)));
Mdot = (rov_M(q + h*qd, p) - rov_M(q - h*qd, p))/(2*h);
N = Mdot - 2*C;
fprintf('Mdot-2C antisimm.  : %.2e (atteso ~1e-8)\n', norm(N + N.', 'fro'));
Gnum = zeros(6,1);
for k = 1:6
    e = zeros(6,1); e(k) = 1;
    Gnum(k) = (potential(q + h*e, p) - potential(q - h*e, p))/(2*h);
end
fprintf('G = grad U         : %.2e\n', norm(G - Gnum));

%% ---------- C) Prove in anello aperto (confronto con riferimenti) ----------
disp('--- C) Anello aperto ---');
z6 = zeros(6,1);
f  = @(t,x,tauf,pp) [x(7:12); rov_accel(x(1:6), x(7:12), tauf(t), pp)];
opt = odeset('RelTol',1e-9,'AbsTol',1e-11);

% C1) salita libera con spinta positiva: v_z terminale
[~,x] = ode45(@(t,x) f(t,x,@(t)zeros(6,1),p), [0 60], [z6; z6], opt);
fprintf('C1 salita libera   vz = %.4f m/s   (rif. 0.2405; analitico 0.240)\n', x(end,9));

% C2) coppia di yaw 5 Nm: r terminale = sqrt(5/2.42)
[~,x] = ode45(@(t,x) f(t,x,@(t)[0;0;0;0;0;5],p), [0 30], [z6; z6], opt);
fprintf('C2 yaw 5 Nm        r  = %.4f rad/s (rif. 1.4374)\n', x(end,12));

% C3) rilascio roll da 20 gradi: semiperiodo ~1.22 s
x0 = [0;0;0;deg2rad(20);0;0; z6];
[t,x] = ode45(@(t,x) f(t,x,@(t)zeros(6,1),p), 0:0.001:6, x0, opt);
idx = find(diff(sign(x(:,4))) ~= 0);
fprintf('C3 roll, zeri a t = %s s (rif. 0.936 2.167 3.384)\n', mat2str(t(idx(1:3)).', 4));

% C4) surge 50 N con veicolo NEUTRO (con spinta positiva compare l'instabilita' di Munk)
pn = p; pn.B = pn.W;
[~,x] = ode45(@(t,x) f(t,x,@(t)[50;0;0;0;0;0],pn), [0 15], [z6; z6], opt);
fprintf('C4 surge 50N neutro vx = %.4f m/s  (rif. 1.5513; analitico 1.551)\n', x(end,7));

%% ---------- funzioni locali ----------
function M = rov_M(q, p)
M = rov_dyn_terms(q, zeros(6,1), p);
end
function U = potential(q, p)
[R,~] = kin_maps(q);
U = (p.W - p.B)*q(3) + [0 0 1]*R*(p.W*p.r_com - p.B*p.r_cob);
end
function qdd = rov_accel(q, qd, tau_nu, p)
[M, C, D, G, Lam] = rov_dyn_terms(q, qd, p);
qdd = M \ (Lam.'*tau_nu - (C + D)*qd - G);
end