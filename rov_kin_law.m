function kc = rov_kin_law(ref, x)
% Wrapper per Simulink: CONTROLLO CINEMATICO (livello velocita'/accelerazione di riferimento)
% Ingressi: ref = [q_d; dq_d; ddq_d] (18x1),  x = [q; qd] (12x1, retroazione dal modello)
% Uscita:   kc = [v; a; e; ed] (24x1)
%   CT, CRAIG : v = qd (velocita' misurata),  a = ddq_d + 2wn*ed + wn^2*e   (CLIK del 2o ordine, livello accelerazione)
%   SL, BB    : v = dq_d + wn*e  (velocita' di riferimento qdr),  a = ddq_d + wn*ed  (qddr)   [appunti 4.2.2-4.2.3]
% e = q_d - q,  ed = dq_d - qd.
c = getappdata(0,'sim_cfg');                 % nessuna cache: legge sempre la configurazione corrente
if ~isstruct(c) || ~isfield(c,'method')
    error('sim_cfg mancante o del modello sbagliato (manca method): esegui init_sim (modello dinamico).');
end
ref = ref(:);  x = x(:);
qr = ref(1:6);  dqr = ref(7:12);  ddqr = ref(13:18);
q  = x(1:6);    qd  = x(7:12);
e  = qr - q;    ed  = dqr - qd;
switch c.method
    case {'CT', 'CRAIG'}
        v = qd;                 a = ddqr + 2*c.wn*ed + c.wn^2*e;
    case {'SL', 'BB'}
        v = dqr + c.wn*e;       a = ddqr + c.wn*ed;
    otherwise
        error('metodo sconosciuto');
end
kc = [v; a; e; ed];
end