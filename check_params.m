% CHECK_PARAMS_ROV  Controlli di coerenza sui parametri (Step 1)
clear; clc;
p = params_rov();
fprintf('--- Allocazione ---\n');
fprintf('rank(T) = %d (atteso 6),  cond(T) = %.2f\n', rank(p.T), cond(p.T));

% 1) Il paper riporta T^+ (eq. 6): confronto con la nostra pseudoinversa (frame FRD)
Tp_paper_yaw = 1.32;                          % |elemento| colonna yaw in [NK24]
Tp_frd = pinv(p.T_frd);
fprintf('Colonna yaw di pinv(T): %.2f  (paper: %.2f)\n', abs(Tp_frd(1,6)), Tp_paper_yaw);

% 2) Wrench massimo per asse (solo propulsori "principali"), confronto con tau_max di [NK24]
tau_paper = [141.29 141.29 199.81 43.56 23.98 37.72];
tau_mine  = [sum(abs(p.T(1,1:4))) sum(abs(p.T(2,1:4))) sum(abs(p.T(3,5:8))) ...
    sum(abs(p.T(4,5:8))) sum(abs(p.T(5,5:8))) sum(abs(p.T(6,1:4)))] * p.fmax;
disp(table(tau_paper.', tau_mine.', 'VariableNames', {'paper','calcolato'}, ...
    'RowNames', {'X','Y','Z','K','M','N'}));

fprintf('--- Restoring ---\n');
fprintf('Peso = %.2f N,  spinta = %.2f N,  COB sopra COM di %.0f cm\n', ...
    p.W, p.B, 100*p.r_cob(3));
% Coppia di richiamo in roll per phi = 10 gradi (piccoli angoli: B*zb*sin(phi))
phi = deg2rad(10);
fprintf('Coppia di richiamo roll a 10 deg: %.2f Nm\n', p.B*p.r_cob(3)*sin(phi));

fprintf('--- Matrici ---\n');
fprintf('M_RB + M_A (diag): '); disp(diag(blkdiag(p.m*eye(3), p.I) + p.MA).');