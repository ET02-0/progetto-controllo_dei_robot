% INIT_SIM  Inizializzazione del modello Simulink rov_dyn.slx
% Mettilo in Model Properties > Callbacks > InitFcn del modello:   init_sim
%
% Scelta delle opzioni: imposta PRIMA nel workspace una struct "opt" (campi opzionali), ad es.
%     opt.scenario = 'drag';   % 'nominal' | 'payload' | 'drag'        (impianto "vero")
%     opt.method   = 'SL';     % 'CT' | 'CRAIG' | 'SL' | 'BB'
%     opt.gain     = 'P';      % 'I' = g*I  |  'P' = precondizionato (vecchio schema, tarato a w=0.10)
%     opt.g        = [];       % [] = default: CRAIG 50 / SL,BB gI 50 / SL,BB prec 2
%     opt.w_orbit  = 0.10;  opt.rich = 1;  opt.T = 150;
% Il controllore usa SEMPRE il modello nominale pn; l'impianto usa pt (scenario).
% Le variabili temporanee hanno nomi tipo kk__ per non sovrascrivere quelle degli script chiamanti (es. run_all_simulink).
% NON usare "clear all" qui: le variabili devono restare nel base workspace per i blocchi.

o = struct('scenario','nominal','method','CT','gain','I','g',[],'w_orbit',0.10,'rich',1,'T',150);
if exist('opt','var') && isstruct(opt)
    fn__ = fieldnames(opt);
    for kk__ = 1:numel(fn__), o.(fn__{kk__}) = opt.(fn__{kk__}); end
end
if isempty(o.g)
    if strcmp(o.method,'CT'), o.g = 0;
    elseif strcmp(o.method,'CRAIG'), o.g = 50;
    elseif strcmp(o.gain,'P'), o.g = 2;
    else, o.g = 50;
    end
end

pn  = params_rov();  pin = rov_pi_nom(pn);
scale = abs(pin);  scale(20) = abs(pin(22));  scale(21) = abs(pin(22));  scale(scale==0) = 1;
IDX = [1:9, 13:19];   sc = scale(IDX);  nth = numel(IDX);
wn = 1.5;
tp = traj_params(o.w_orbit, o.rich);
pt = local_scenario(o.scenario, pn);

A0 = [0 1; -wn^2 -2*wn];  Kl = kron(eye(2), A0.') + kron(A0.', eye(2));
Pl = reshape(-Kl\reshape(eye(2),[],1), 2, 2);

if strcmp(o.method,'CT')
    Gam = zeros(nth);
elseif strcmp(o.gain,'I')
    Gam = o.g*eye(nth);
else
    S0 = local_sigma(tp, sc, IDX, 20, o.T, 651);
    Gam = o.g*inv(S0/max(eig(S0)) + 1e-3*eye(nth));
end

sim_cfg = struct('method',o.method, 'pin',pin, 'IDX',IDX, 'sc',sc, 'Gam',Gam, 'wn',wn, ...
                 'P21',Pl(2,1), 'P22',Pl(2,2), ...
                 'Kd', wn*diag([mean(pin(1:3))*ones(3,1); mean(pin(4:6))*ones(3,1)]), ...
                 'lb', 0.3*pin(1:6), 'pt',pt, 'vc',[], 'tp',tp, 'T',o.T, ...
                 'scenario',o.scenario, 'gain',o.gain, 'g',o.g, 'rich',o.rich);

setappdata(0, 'sim_cfg', sim_cfg);      % letto dai wrapper rov_*.m (niente evalin, niente parametri nei blocchi)
% variabili usate dai blocchi Simulink
q0 = traj_ref(0, tp);  qd0 = zeros(6,1);  th0 = pin(IDX)./sc;  x0 = [q0; qd0];
Tpinv_g = pn.Tpinv;  T_g = pn.T;  fmax_g = pn.fmax;  T_end = o.T;
pi_true = rov_pi_nom(pt);  scale_g = scale(IDX);

clear rov_plant_acc rov_ctrl_law rov_adapt_law rov_traj_blk rov_kin_law      % azzera le cache persistent
fprintf('init_sim: scenario=%s | metodo=%s | gain=%s | g=%g | w=%.2f | rich=%d | T=%g\n', ...
        o.scenario, o.method, o.gain, o.g, o.w_orbit, o.rich, o.T);

%% ---- funzioni locali ----
function pt = local_scenario(name, pn)
    pt = pn;
    switch name
        case 'nominal'
        case 'payload', pt.m = pn.m + 1.5;  pt.W = pn.W + 1.5*9.81;
        case 'drag',    pt.DL = 1.5*pn.DL;  pt.DNL = 1.5*pn.DNL;  pt.MA = 0.8*pn.MA;
        otherwise, error('scenario sconosciuto: %s', name);
    end
end
function S = local_sigma(tp, sc, IDX, t0, t1, n)
    ts = linspace(t0, t1, n);  S = zeros(numel(IDX));
    for k = 1:n
        [qr, dqr, ddqr] = traj_ref(ts(k), tp);
        Y = rov_regressor(qr, dqr, dqr, ddqr);  Y = Y(:,IDX).*sc(:).';
        S = S + (Y.'*Y)/n;
    end
end