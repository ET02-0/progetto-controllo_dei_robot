% INIT_KIN  Inizializzazione del modello Simulink rov_kin.slx (controllo puramente cinematico)
% InitFcn del modello:  init_kin
tp = traj_params(0.10);                       % traiettoria semplice, come run_kinematic.m
sim_cfg = struct('tp', tp);                   % letto da rov_traj_blk
setappdata(0, 'sim_cfg', sim_cfg);
K = 1.5;  wn = 1.5;
off = [0.5; -0.4; 0.3; 0.2; -0.15; 0.3];      % errore iniziale e(0) = q_r - q
[qr0, dqr0] = traj_ref(0, tp);
q0k = qr0 - off;  dq0k = dqr0;  T_end = 10;
clear rov_traj_blk