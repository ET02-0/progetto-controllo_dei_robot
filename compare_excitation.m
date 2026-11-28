% COMPARE_EXCITATION  Step 4a-bis: traiettoria semplice vs arricchita (matrice Sigma)
% Richiede: params_rov, kin_maps, rov_regressor, rov_pi_nom, traj_ref, traj_params
clear; clc; close all;
p = params_rov();  pin = rov_pi_nom(p);
scale = abs(pin);  scale(20) = abs(pin(22));  scale(21) = abs(pin(22));  scale(scale==0) = 1;
keep = [1:9, 13:22];
groups = { 'inerzie effettive (6)',     1:6;
    'attrito quadratico (6)',    13:18;
    'attrito lineare xyz (3)',   7:9;
    'idrostatica dF,w (4)',      19:22;
    'sottoinsieme 13 (meff,DQ,dF)', [1:6, 13:18, 19];
    'tutti (19)',                keep };
cfg = { 0.10, 0, 'BASE  lenta ';  0.10, 1, 'RICCA lenta ';
    0.40, 0, 'BASE  veloce';  0.40, 1, 'RICCA veloce' };
ts = (30:0.05:90).';  dt = ts(2) - ts(1);
figure('Name','Spettro di Sigma','Color','w');
for c = 1:size(cfg,1)
    tp = traj_params(cfg{c,1}, cfg{c,2});
    Sg = zeros(22);  fpk = 0;  vmax = 0;
    for k = 1:numel(ts)
        [qr, dqr, ddqr] = traj_ref(ts(k), tp);
        Y = rov_regressor(qr, dqr, dqr, ddqr) .* scale.';
        Sg = Sg + (Y.'*Y)*dt;
        [M, C, D, G, Lam] = rov_dyn_terms(qr, dqr, p);
        f = p.Tpinv*(Lam.'\(M*ddqr + C*dqr + D*dqr + G));      % feedforward sui propulsori
        fpk = max(fpk, max(abs(f)));  vmax = max(vmax, norm(dqr(1:3)));
    end
    fprintf('--- %s: picco |f_i| = %.1f N (max %.1f), |v|max = %.2f m/s\n', cfg{c,3}, fpk, p.fmax, vmax);
    for g = 1:size(groups,1)
        idx = groups{g,2};
        ev = sort(max(eig(Sg(idx,idx)),0), 'descend');
        fprintf('   %-30s rango = %2d/%2d   lmin/lmax = %.1e\n', groups{g,1}, ...
            sum(ev/ev(1) > 1e-6), numel(idx), ev(end)/ev(1));
    end
    ev = sort(max(eig(Sg(keep,keep)),0), 'descend');
    semilogy(ev/ev(1), 'o-', 'LineWidth', 1.3); hold on;
end
grid on; xlabel('indice'); ylabel('\lambda_i / \lambda_{max}'); ylim([1e-14 2]);
legend(cfg(:,3), 'Location','southwest'); title('Autovalori normalizzati di \Sigma (19 parametri)');

figure('Name','Traiettoria arricchita','Color','w');
tp = traj_params(0.40, 1);  tt = 0:0.1:90;  Q = zeros(numel(tt), 6);
for k = 1:numel(tt), Q(k,:) = traj_ref(tt(k), tp).'; end
subplot(1,2,1); plot3(Q(:,1),Q(:,2),Q(:,3),'LineWidth',1.2); axis equal; grid on;
xlabel('x'); ylabel('y'); zlabel('z'); title('Posizione');
subplot(1,2,2); plot(tt, rad2deg(Q(:,4:5)),'LineWidth',1.2); grid on;
xlabel('t [s]'); ylabel('[deg]'); legend('\phi','\theta'); title('Roll e pitch');