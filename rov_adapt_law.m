function dth = rov_adapt_law(kc, x, qdd, th)
% Wrapper per Simulink: LEGGE DI ADATTAMENTO (derivata dei parametri normalizzati theta)
% Ingressi: kc (24x1) dal blocco cinematico, x = [q; qd], qdd (6x1, usata solo da Craig), th (16x1)
%   'CT'        : dth = 0
%   'CRAIG'     : dth = Gam*Yn(q,qd,qdd)' * M^(-T) * (P21*e + P22*ed)       (richiede qdd misurata)
%   'SL' | 'BB' : dth = Gam*Yn(q,qd,v,a)' * (v - qd)                          (non richiede qdd)
% L'uscita entra in un Integrator: l'anello algebrico impianto -> adattamento -> impianto e' spezzato.
c = getappdata(0,'sim_cfg');                 % nessuna cache: legge sempre la configurazione corrente
if ~isstruct(c) || ~isfield(c,'method')
    error('sim_cfg mancante o del modello sbagliato (manca method): esegui init_sim (modello dinamico).');
end
kc = kc(:);  x = x(:);  th = th(:);
q = x(1:6);  qd = x(7:12);
v = kc(1:6);  a = kc(7:12);  e = kc(13:18);  ed = kc(19:24);
dth = zeros(numel(c.IDX),1);
switch c.method
    case 'CT'
        return
    case {'SL', 'BB'}
        Y = rov_regressor(q, qd, v, a);
        dth = c.Gam*((Y(:,c.IDX).*c.sc(:).').'*(v - qd));
    case 'CRAIG'
        pih = c.pin;  pih(c.IDX) = th.*c.sc(:);
        [Rm, Tm] = kin_maps(q);  Lm = blkdiag(Rm.', Tm);
        Mh = Lm.'*diag(max(pih(1:6), c.lb))*Lm;
        Yq = rov_regressor(q, qd, qd, qdd(:));
        dth = c.Gam*((Yq(:,c.IDX).*c.sc(:).').'*(Mh.'\(c.P21*e + c.P22*ed)));
        d6 = dth(1:6);
        d6((th(1:6).*c.sc(1:6) <= c.lb) & (d6 < 0)) = 0;
        dth(1:6) = d6;
end
end
