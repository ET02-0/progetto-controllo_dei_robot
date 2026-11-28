% POST_SIM  Metriche dalla simulazione di rov_dyn (stesso formato di run_sl_bs.m)
% Legge dal workspace i log (qualunque formato: Array, Structure With Time, timeseries; qualunque passo):
%     log_x (12: q e qd)  [oppure log_q (6)],   log_ref (18: qd, dqd, ddqd)  [oppure log_qr (6)],
%     log_th (16),   log_f (8 forze dei propulsori dopo la Saturation, opzionale)
% I segnali vengono ricampionati su una griglia comune a 0.2 s, quindi i passi di log possono essere diversi.
c = sim_cfg;  Tend = c.T;  tg = (0:0.2:Tend).';
need = {'log_th'};
if exist('log_x','var'), need{end+1} = 'log_x'; else, need{end+1} = 'log_q'; end
if exist('log_ref','var'), need{end+1} = 'log_ref'; else, need{end+1} = 'log_qr'; end
for kk__ = 1:numel(need)
    if ~exist(need{kk__},'var')
        error(['Log "' need{kk__} '" non trovato nel workspace. Attiva il logging (To Workspace o Scope > Logging) ' ...
               'con questo nome di variabile; se usi sim(), controlla anche dentro la variabile "out".']);
    end
end
if exist('log_x','var'),   Xq  = local_log(log_x,   Tend, tg); Xq = Xq(:,1:6);   else, Xq  = local_log(log_q,  Tend, tg); end
if exist('log_ref','var'), Xqr = local_log(log_ref, Tend, tg); Xqr = Xqr(:,1:6); else, Xqr = local_log(log_qr, Tend, tg); end
Xth = local_log(log_th, Tend, tg);
t = tg;  T = t(end);
E = Xqr - Xq;                                   % errore sul riferimento
h = t >= 0.6*T;
th  = Xth.*c.sc(:).';
err = (th - pi_true(c.IDX).')./scale_g(:).';    % errore di stima normalizzato (metrica comune)
fprintf('[%s | %s | gain=%s | g=%g | rich=%d]\n', c.scenario, c.method, c.gain, c.g, c.rich);
fprintf('%-6s e_pos rms=%.1e | max=%.2e | e_ang rms=%.1e | |pi~|=%.3f | DL=%.2f DQtr=%.2f ang=%.3f meff=%.2f\n', ...
    c.method, sqrt(mean(E(h,1:3).^2,'all')), max(abs(E(:,1:3)),[],'all'), sqrt(mean(E(h,4:6).^2,'all')), ...
    norm(err(end,:)), norm(err(end,7:9)), norm(err(end,10:12)), norm(err(end,[4 5 6 13 14 15])), norm(err(end,1:3)));
if exist('log_f','var')
    Xf = local_log(log_f, Tend, tg);
    if size(Xf,2) == 8                           % solo se e' davvero il segnale a 8 componenti (dopo la Saturation)
        fprintf('picco |f_i| = %.1f N (limite %.1f N), tempo saturato = %.1f %%\n', max(abs(Xf),[],'all'), fmax_g, ...
                100*mean(any(abs(Xf) >= fmax_g*(1-1e-9), 2)));
    else
        fprintf('(log_f ha %d componenti, non 8: salto la statistica sui propulsori)\n', size(Xf,2));
    end
end
if ~exist('no_plots','var') || ~no_plots
    figure('Name','post_sim','Color','w');
    subplot(2,1,1); semilogy(t, max(vecnorm(E(:,1:3),2,2),1e-12), 'LineWidth',1.2); grid on;
    ylabel('||e_{pos}|| [m]'); title(['Errore di posizione - ' c.method]);
    subplot(2,1,2); semilogy(t, max(vecnorm(err,2,2),1e-9), 'LineWidth',1.2); grid on;
    xlabel('t [s]'); ylabel('||\pi~|| normalizzato'); title('Errore di stima');
end

%% ---- funzione locale: porta un log qualsiasi su N x m, ricampionato sulla griglia tg ----
function Xg = local_log(v, Tend, tg)
    t = [];
    if isa(v, 'timeseries')
        t = v.Time(:);  X = squeeze(v.Data);
    elseif isstruct(v) && isfield(v, 'time')
        t = v.time(:);  X = squeeze(v.signals.values);
    else
        X = squeeze(v);
    end
    if ~isempty(t) && size(X,1) ~= numel(t) && size(X,2) == numel(t), X = X.'; end
    if isempty(t), t = linspace(0, Tend, size(X,1)).'; end   % Array senza tempo: campionamento uniforme su [0, T]
    Xg = interp1(t, X, tg, 'linear', 'extrap');
end