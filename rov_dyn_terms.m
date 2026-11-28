function [M, C, D, G, Lam] = rov_dyn_terms(q, qd, p)
% ROV_DYN_TERMS  Termini dinamici del BlueROV2 Heavy in coordinate di Eulero
%
%   M(q) qdd + C(q,qd) qd + D(q,qd) qd + G(q) = tau_q
%
%   q = [x y z phi theta psi]'   (mondo z-up, Euler ZYX)
%   nu = [v_body; omega_body] = Lam(q)*qd,   Lam = blkdiag(R', T)
%
% Costruzione (energia cinetica di corpo + fluido ideale, Fossen):
%   M_nu = M_RB + M_A   (costante nel body frame)
%   M(q) = Lam' * M_nu * Lam
%   C    : simboli di Christoffel di M(q) -> include Coriolis di M_RB e M_A
%          e garantisce Mdot - 2C antisimmetrica (serve a Slotine-Li / backstepping)
%   D    = Lam' * (DL + DNL*diag|nu|) * Lam   (dissipativo, NON entra in C)
%   G    = grad U,  U = (W*r_com - B*r_cob) . R' e_z  + (W-B) z
%   tau_q = Lam' * tau_nu,   tau_nu = p.T * f   (wrench in body frame)
%
% NOTA: la somma di Christoffel va fatta su TUTTI i k = 1..6. Con massa aggiunta
% anisotropa M11 = R*MA11*R' dipende dagli angoli, quindi i termini con
% qd(1:3) non sono nulli.
q = q(:); qd = qd(:);
[R, T, dR, dT] = kin_maps(q);
Lam = blkdiag(R.', T);

% ---- Massa nel body frame ----
r = p.r_com;
S = [0 -r(3) r(2); r(3) 0 -r(1); -r(2) r(1) 0];
Mnu = [p.m*eye(3), -p.m*S; p.m*S, p.I - p.m*(S*S)] + p.MA;
M = Lam.'*Mnu*Lam;

% ---- dM/dq_k  (solo k = 4,5,6: gli angoli) ----
dM = zeros(6,6,6);
for k = 1:3
    dLam = blkdiag(dR(:,:,k).', dT(:,:,k));
    dM(:,:,3+k) = dLam.'*Mnu*Lam + Lam.'*Mnu*dLam;
end

% ---- Coriolis: Christoffel di prima specie ----
C = zeros(6,6);
for i = 1:6
    for j = 1:6
        c = 0;
        for k = 1:6
            c = c + 0.5*(dM(i,j,k) + dM(i,k,j) - dM(j,k,i))*qd(k);
        end
        C(i,j) = c;
    end
end

% ---- Attrito idrodinamico ----
nu  = Lam*qd;
Dnu = p.DL + p.DNL*diag(abs(nu));
D   = Lam.'*Dnu*Lam;

% ---- Restoring (peso e spinta) ----
w = p.W*p.r_com - p.B*p.r_cob;      % [N m] nel body frame
G = zeros(6,1);
G(3) = p.W - p.B;                    % forza netta verticale (negativa se positivo)
for k = 1:3
    G(3+k) = [0 0 1]*dR(:,:,k)*w;
end
end