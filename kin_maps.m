function [R, T, dR, dT] = kin_maps(q)
% KIN_MAPS  Mappe cinematiche per q = [x y z phi theta psi]' (Euler ZYX)
%   R  : body -> world,  R = Rz(psi)*Ry(theta)*Rx(phi)
%   T  : omega_body = T(phi,theta)*[dphi; dtheta; dpsi]
%   dR : 3x3x3, dR(:,:,k) = dR/d(phi, theta, psi) per k = 1,2,3
%   dT : 3x3x3, dT(:,:,k) = dT/d(phi, theta, psi)  (dT/dpsi = 0)
% Stesse formule del codice di Luigi (Calculate_M/C), qui centralizzate.
phi = q(4); th = q(5); psi = q(6);
cph = cos(phi); sph = sin(phi);
cth = cos(th);  sth = sin(th);
cps = cos(psi); sps = sin(psi);

if abs(cth) < 1e-3
    warning('kin_maps:gimbal', 'cos(theta) ~ 0: vicino alla singolarita'' ZYX.');
end

Rz = [cps -sps 0; sps cps 0; 0 0 1];
Ry = [cth 0 sth; 0 1 0; -sth 0 cth];
Rx = [1 0 0; 0 cph -sph; 0 sph cph];
R  = Rz*Ry*Rx;

dRz = [-sps -cps 0; cps -sps 0; 0 0 0];
dRy = [-sth 0 cth; 0 0 0; -cth 0 -sth];
dRx = [0 0 0; 0 -sph -cph; 0 cph -sph];
dR = zeros(3,3,3);
dR(:,:,1) = Rz*Ry*dRx;
dR(:,:,2) = Rz*dRy*Rx;
dR(:,:,3) = dRz*Ry*Rx;

T = [1,    0,    -sth;
     0,  cph,  sph*cth;
     0, -sph,  cph*cth];

dT = zeros(3,3,3);
dT(:,:,1) = [0 0 0;  0 -sph  cph*cth;  0 -cph -sph*cth];
dT(:,:,2) = [0 0 -cth; 0 0 -sph*sth; 0 0 -cph*sth];
% dT(:,:,3) = 0 (T non dipende da psi)
end