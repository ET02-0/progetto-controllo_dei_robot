function p = params_rov()
% PARAMS_ROV  Parametri del BlueROV2 Heavy (Tavola 1)
%
% CONVENZIONI :
%   - Mondo: z verso l'ALTO (ENU).   - Corpo: FLU (Forward-Left-Up), origine nel COM.
%   - q = [x y z phi theta psi]', Euler ZYX: R = Rz(psi)*Ry(theta)*Rx(phi)
%   - omega_body = T(phi,theta)*[dphi; dtheta; dpsi]
%
% FONTI
%   [NK24] P. Ng, M. Krieg, "Modifications to ArduSub That Improve BlueROV SITL
%          Accuracy and Design of Hybrid Autopilot", Appl. Sci. 14(17), 7453, 2024.
%          (Sez. 2.2.1 allocazione, Sez. 2.2.4 modello idrodinamico dell'Heavy)
%   [Wu18] C.J. Wu, "6-DoF Modelling and Control of a ROV", MSc thesis, Flinders, 2018.
%   [vB22] M. von Benzon et al., J. Mar. Sci. Eng. 10(12):1898, 2022 (BlueROV2 standard).
%   [Fos21] T.I. Fossen, Handbook of Marine Craft Hydrodynamics and Motion Control, 2021.
%
% Le voci marcate [ASSUNZIONE] NON provengono da una fonte verificata: sono scelte
% nostre, da dichiarare come tali nel report.

g = 9.81;                                   % [m/s^2]
rho_w = 1000;                               % [kg/m^3] acqua dolce, non usata ora

%% ---------------- Corpo rigido ----------------
p.m   = 11.5;                               % [kg]  massa Heavy            [NK24, 2.2.4]
% Inerzie: [NK24] fornisce solo Izz=1.0 kg m^2 (fit sul loro veicolo zavorrato) e
% rimanda a [Wu18] per gli altri assi. Come base usiamo i valori del BlueROV2
% standard di [vB22] (riportati anche da altre fonti). [DA VERIFICARE su Wu18]
p.Ixx = 0.26;  p.Iyy = 0.23;  p.Izz = 0.37; % [kg m^2]
p.I   = diag([p.Ixx p.Iyy p.Izz]);
p.r_com = [0; 0; 0];                        % COM nell'origine del corpo   [ASSUNZIONE]

%% ---------------- Galleggiamento (restoring) ----------------
p.W  = p.m*g;                               % peso [N]
p.B  = p.W + 0.03*p.W;                      % spinta: veicolo positiva       [ASSUNZIONE]
% [NK24] riporta COB a 2 cm dal COG. In FLU (z su) lo poniamo SOPRA il COM
% (configurazione fisicamente stabile in roll/pitch).   [segno da verificare]
p.r_cob = [0; 0; 0.02];                     % [m] COB nel body frame

%% ---------------- Massa aggiunta (diagonale) ----------------
% [NK24, 2.2.4]: lineari [kg], angolari [kg m^2]
p.MA = diag([5.5 12.7 14.57  0.10 0.12 0.12]);

%% ---------------- Attrito idrodinamico (diagonale) ----------------
% [NK24, 2.2.4]:  D(nu) = DL + DNL*|nu|  (termine quadratico = coeff*|v|*v)
p.DL  = diag([4.03 6.22 5.18  0 0 0]);      % [Ns/m] e [Ns/rad]
p.DNL = diag([18.18 21.66 36.99  2.08 2.42 2.42]); % [Ns^2/m^2] e [Ns^2/rad^2]

%% ---------------- Propulsori ----------------
% Matrice di allocazione [NK24, eq.(4)], frame FRD/NED, tau = T*f (f: 8 forze [N]).
% ATTENZIONE: nel paper la riga di yaw riporta 0.99, incompatibile con la loro
% pseudoinversa (1.32) e con tau_max,yaw = 37.72 Nm. Con 0.19 tutto torna
% (1/(4*0.19)=1.32 ; 4*0.19*49.95=37.9). Usiamo 0.19 (refuso nel paper). 
T_frd = [ -0.71 -0.71  0.71  0.71  0     0     0     0;
    0.71 -0.71  0.71 -0.71  0     0     0     0;
    0     0     0     0     1.0   1.0   1.0   1.0;
    -0.06  0.06 -0.06  0.06  0.22 -0.22  0.22 -0.22;
    -0.06 -0.06  0.06  0.06 -0.12 -0.12  0.12  0.12;
    0.19 -0.19 -0.19  0.19  0     0     0     0 ];
% FRD -> FLU: rotazione di pi attorno a x, cioe' si ribaltano y e z (righe 2,3,5,6)
p.T_frd = T_frd;
p.T     = diag([1 -1 -1 1 -1 -1]) * T_frd;  % 6x8 in FLU
p.Tpinv = pinv(p.T);                        % 8x6, allocazione a norma minima
% Limite per propulsore: derivato da tau_max,surge = 141.29 N [NK24]
%   141.29/(4*0.71) ~ 49.9 N ; da heave 199.81/4 = 49.95 N.   [DERIVATO]
p.fmax = 49.95;                             % [N] simmetrico (T200); in realta' la spinta
% inversa e' leggermente minore [DA RAFFINARE]

%% ---------------- Valori "veri" per la stima adattiva (da definire dopo) ----------------
% theta = [m; Ixx; Iyy; Izz; ...] sara' fissato quando costruiremo il regressore.
end