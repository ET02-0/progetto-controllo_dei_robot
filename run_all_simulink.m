% RUN_ALL_SIMULINK  Esegue in sequenza i casi di validazione del modello Simulink e confronta con i valori attesi
% Prima di lanciarlo: il modello deve avere InitFcn = init_sim e i To Workspace log_x, log_ref, log_th (e log_f).
% Ogni simulazione richiede da 1 a 5 minuti (Craig e i casi 'P' sono i piu' lenti):
% riduci la lista "sel" per lanciare solo alcuni casi.
clear; clc;
model = 'ROV_control';                 % <-- nome del tuo modello
load_system(model);

% scenario, metodo, gain, traiettoria (1 arricchita / 0 semplice), valori attesi "e_pos rms | |pi~|"
C = { 'nominal','CT',   'I',1, '~1e-10 | 0';
      'nominal','CRAIG','I',1, '~1e-10 | <1e-7';
      'nominal','SL',   'I',1, '~1e-10 | <1e-7';
      'nominal','BB',   'I',1, '~1e-10 | <1e-7';
      'drag',   'CT',   'I',1, '1.3e-2 | 1.513';
      'drag',   'CRAIG','I',1, '4.5e-3 | 0.560';
      'drag',   'SL',   'I',1, '1.7e-4 | 0.322';
      'drag',   'BB',   'I',1, '1.4e-4 | 0.312';
      'drag',   'CRAIG','P',1, '3.7e-5 | 0.022';
      'drag',   'SL',   'P',1, '2.2e-6 | 0.000';
      'drag',   'BB',   'P',1, '6.9e-7 | 0.000';
      'payload','CT',   'I',1, '1.5e-1 | 4.350';
      'payload','CRAIG','I',1, '9.1e-4 | 0.151';
      'payload','SL',   'I',1, '1.1e-4 | 0.223';
      'payload','BB',   'I',1, '6.8e-5 | 0.207';
      'payload','CRAIG','P',1, '4.6e-4 | 0.072';
      'payload','SL',   'P',1, '1.2e-5 | 0.001';
      'payload','BB',   'P',1, '3.6e-6 | 0.001';
      'drag',   'SL',   'I',0, '6.1e-5 | 1.238   (traiettoria semplice)';
      'drag',   'SL',   'P',0, '1.0e-4 | 2.308   (traiettoria semplice)';
      'payload','SL',   'I',0, '6.3e-5 | 0.766   (traiettoria semplice)';
      'payload','SL',   'P',0, '1.5e-3 | 33.479  (traiettoria semplice)' };
sel = 1:size(C,1);                     % <-- es.  sel = 1:4  per i soli casi nominali
logs = {'log_x','log_ref','log_th','log_f'};
no_plots = true;
for kc__ = sel
    cs = C(kc__,:);                                   % copia locale del caso (init_sim non la tocca)
    opt = struct('scenario',cs{1}, 'method',cs{2}, 'gain',cs{3}, 'rich',cs{4});
    fprintf('\n[%d/%d] scenario=%s metodo=%s gain=%s rich=%d   atteso: %s\n', kc__, size(C,1), cs{1}, cs{2}, cs{3}, cs{4}, cs{5});
    clear log_x log_ref log_th log_f                 % evita risultati vecchi
    init_sim                                          % imposta sim_cfg per QUESTO caso (non ci si affida solo all'InitFcn)
    if ~(strcmp(sim_cfg.method, cs{2}) && strcmp(sim_cfg.scenario, cs{1}) && strcmp(sim_cfg.gain, cs{3}))
        error('init_sim non ha letto opt: sim_cfg = %s/%s/%s', sim_cfg.scenario, sim_cfg.method, sim_cfg.gain);
    end
    out = sim(model);
    for i = 1:numel(logs)                             % con "Single simulation output" i log stanno dentro out
        try, assignin('base', logs{i}, out.get(logs{i})); catch, end %#ok<NOCOMMA>
    end
    if ~exist('log_x','var') || ~exist('log_ref','var') || ~exist('log_th','var')
        error('Log non trovati dopo la simulazione: attiva il logging (To Workspace o Scope > Logging) con i nomi log_x, log_ref, log_th.');
    end
    post_sim
end
clear no_plots