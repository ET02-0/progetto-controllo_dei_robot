function [qr, dqr, ddqr] = rov_traj_blk(t)
% Wrapper per Simulink: riferimento q_d, dq_d, ddq_d all'istante t (usa sim_cfg.tp dal base workspace)
c = getappdata(0,'sim_cfg');                 % nessuna cache: legge sempre la configurazione corrente
if ~isstruct(c) || ~isfield(c,'tp')
    error('sim_cfg mancante: esegui init_sim (modello dinamico) o init_kin (modello cinematico).');
end
[qr, dqr, ddqr] = traj_ref(t, c.tp);
end