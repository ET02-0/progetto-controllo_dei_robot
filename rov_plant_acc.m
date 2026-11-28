function qdd = rov_plant_acc(q, qd, tau_nu)
% Wrapper per Simulink: accelerazione dell'IMPIANTO "vero" (parametri sim_cfg.pt)
%   M qdd + C qd + D qd + G = Lam' * tau_nu      (tau_nu: wrench nel body frame)
% Se sim_cfg.vc non e' vuoto: corrente costante nel mondo, attrito sulla velocita' relativa.
c = getappdata(0,'sim_cfg');                 % nessuna cache: legge sempre la configurazione corrente
if ~isstruct(c) || ~isfield(c,'pt')
    error('sim_cfg mancante o del modello sbagliato: esegui init_sim (modello dinamico).');
end
q = q(:);  qd = qd(:);  tau_nu = tau_nu(:);
[M, C, D, G, Lam] = rov_dyn_terms(q, qd, c.pt);
if isempty(c.vc)
    drag = D*qd;
else
    Rm = kin_maps(q);
    nur = Lam*qd;  nur(1:3) = nur(1:3) - Rm.'*c.vc(:);
    drag = Lam.'*((c.pt.DL + c.pt.DNL*diag(abs(nur)))*nur);
end
qdd = M\(Lam.'*tau_nu - C*qd - drag - G);
end