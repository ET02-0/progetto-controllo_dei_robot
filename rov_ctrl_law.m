function tau_nu = rov_ctrl_law(kc, x, th)
% Wrapper per Simulink: LEGGE DI CONTROLLO DINAMICA (modello nominale + parametri stimati)
% Ingressi: kc = [v; a; e; ed] dal blocco cinematico (24x1),  x = [q; qd] (12x1),  th = parametri normalizzati (16x1)
%   tau_q = Y(q, qd, v, a)*pi_hat + Kd*(v - qd)  [+ wn*Kd*e per il backstepping 'BB']
%   Per CT/CRAIG v = qd, quindi il termine Kd*(v-qd) e' nullo: resta la coppia calcolata M^ a + C^ qd + D^ qd + G^.
% Uscita: wrench nel body frame tau_nu = Lam' \ tau_q  (allocazione e saturazione nel modello).
% Nessun ingresso di accelerazione misurata: evita anelli algebrici (l'adattamento e' in rov_adapt_law).
c = getappdata(0,'sim_cfg');                 % nessuna cache: legge sempre la configurazione corrente
if ~isstruct(c) || ~isfield(c,'method')
    error('sim_cfg mancante o del modello sbagliato (manca method): esegui init_sim (modello dinamico).');
end
kc = kc(:);  x = x(:);  th = th(:);
q = x(1:6);  qd = x(7:12);
v = kc(1:6);  a = kc(7:12);  e = kc(13:18);
pih = c.pin;  pih(c.IDX) = th.*c.sc(:);
tq = rov_regressor(q, qd, v, a)*pih + c.Kd*(v - qd);
if strcmp(c.method, 'BB'), tq = tq + c.wn*c.Kd*e; end
[Rm, Tm] = kin_maps(q);
Lam = blkdiag(Rm.', Tm);
tau_nu = Lam.'\tq;
end
