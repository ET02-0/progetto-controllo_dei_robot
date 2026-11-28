% TEST_REGRESSOR  Step 4a: validazione del regressore + anteprima di eccitazione
% Richiede: params_rov, kin_maps, rov_dyn_terms, rov_regressor, rov_pi_nom, traj_ref, traj_params
clear; clc;
p = params_rov();
[pin, names] = rov_pi_nom(p);

%% ---------- A) Y*pi = M a + C v + D qd + G su punti casuali ----------
rng(1);
worst = 0;
for n = 1:20
    q  = 2*rand(6,1)-1;  qd = 2*rand(6,1)-1;  v = 2*rand(6,1)-1;  a = 2*rand(6,1)-1;
    [M, C, D, G] = rov_dyn_terms(q, qd, p);
    lhs = M*a + C*v + D*qd + G;
    worst = max(worst, max(abs(rov_regressor(q,qd,v,a)*pin - lhs)));
end
fprintf('A) max |Y*pi - (M a + C v + D qd + G)| su 20 punti: %.2e  (atteso ~1e-14)\n\n', worst);

%% ---------- B) Anteprima eccitazione: Sigma = int Y'Y dt lungo la traiettoria ----------
% Colonne normalizzate con i valori nominali (adimensionalizzazione, cfr. nota 3 degli appunti).
% w_x, w_y hanno nominale 0: si usa la scala di w_z (2.324 N m).
scale = abs(pin);  scale(20) = abs(pin(22));  scale(21) = abs(pin(22));
scale(scale == 0) = 1;
keep = [1:9, 13:22];                          % tolgo DL angolari (nominale 0): 19 parametri
groups = { 'inerzie effettive (6)',      1:6;
    'attrito quadratico (6)',     13:18;
    'attrito lineare x,y,z (3)',  7:9;
    'idrostatica dF,w (4)',       19:22;
    'payload: mz, dF (2)',        [3 19];
    'tutti (19)',                 keep };
speeds = [0.10 0.40];  sn = {'LENTA','VELOCE'};
ts = (30:0.05:90).';  dt = ts(2) - ts(1);
for s = 1:2
    tp = traj_params(speeds(s), 1);
    Sg = zeros(22);
    for k = 1:numel(ts)
        [qr, dqr, ddqr] = traj_ref(ts(k), tp);
        Y = rov_regressor(qr, dqr, dqr, ddqr) .* scale.';
        Sg = Sg + (Y.'*Y)*dt;
    end
    fprintf('B) %s: rango di Sigma (soglia 1e-6 sugli autovalori normalizzati)\n', sn{s});
    for g = 1:size(groups,1)
        idx = groups{g,2};
        ev = sort(max(eig(Sg(idx,idx)),0), 'descend');
        fprintf('   %-28s rango = %2d/%2d   lambda_min/lambda_max = %.1e\n', groups{g,1}, ...
            sum(ev/ev(1) > 1e-6), numel(idx), ev(end)/ev(1));
    end
    fprintf('\n');
end