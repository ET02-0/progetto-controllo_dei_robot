function tp = traj_params(w, rich)
% TRAJ_PARAMS  Parametri della traiettoria di ispezione (vedi traj_ref.m)
%   w    : velocita' angolare attorno al pilone [rad/s]
%          w = 0.10 -> LENTA (0.2 m/s sul cerchio)   w = 0.40 -> VELOCE (0.8 m/s)
%   rich : 0 (default) traiettoria elicoidale semplice  [identica allo Step 3]
%          1          traiettoria ARRICCHITA per l'eccitazione dei parametri
if nargin < 2, rich = 0; end
tp.w      = w;
tp.R0     = 2.0;     % [m]    raggio medio dell'orbita attorno all'asse del pilone
tp.vz     = 0.02;    % [m/s]  velocita' di discesa (per unita' di sigma)
tp.z0     = -3.0;    % [m]    profondita' iniziale (z verso l'alto)
tp.Tramp  = 8.0;     % [s]    rampa di partenza da fermo
tp.rich   = rich;
if rich == 0
    tp.Aphi = 0.15; tp.Ophi = 0.35;                          % roll
    tp.Atheta = 0.10; tp.Otheta = 0.25; tp.btheta = 1.0;     % pitch
    tp.Ar = 0; tp.Or = 0.30;                                 % respiro radiale (assente)
    tp.Az = 0; tp.Oz = 0.45;                                 % oscillazione verticale (assente)
    tp.Apsi = 0; tp.Opsi = 0.60;                             % ventaglio di yaw (assente)
else
    tp.Ar   = 0.50; tp.Or   = 0.30;   % avvicinamento/allontanamento dal pilone (eccita il surge)
    tp.Az   = 0.30; tp.Oz   = 0.45;   % oscillazione verticale (eccita l'heave)
    tp.Apsi = 0.25; tp.Opsi = 0.60;   % ventaglio di yaw attorno alla direzione del pilone
    tp.Aphi = 0.20; tp.Ophi = 1.00;   % roll piu' rapido (eccita le inerzie angolari)
    tp.Atheta = 0.15; tp.Otheta = 0.80; tp.btheta = 1.0;
end
end