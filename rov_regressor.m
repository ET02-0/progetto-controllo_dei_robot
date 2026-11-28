function Y = rov_regressor(q, qd, v, a)
% ROV_REGRESSOR  Regressore Y(q,qd,v,a) tale che
%
%     Y * pi = M(q) a + C(q,qd) v + D(q,qd) qd + G(q)
%
% Con v = qd, a = qdd si ottiene la dinamica vera (usato da Craig).
% Con v = dq_r, a = ddq_r (e qd misurata) si ottiene il regressore di
% Slotine-Li / backstepping adattivo (non serve l'accelerazione misurata).
% Il termine di attrito e' valutato sulla velocita' MISURATA qd (Y_drag(q,qd)).
%
% VETTORE DEI PARAMETRI (22):  pi = [ meff(6); DL(6); DNL(6); dF; w(3) ]
%   meff = diag(M_RB + M_A) = [m+Xu, m+Yv, m+Zw, Ixx+K, Iyy+M, Izz+N]
%          (massa e massa aggiunta compaiono SOLO come somma: con r_com = 0
%           l'energia cinetica dipende da M_RB + M_A, quindi C ed M le vedono insieme)
%   DL   = coefficienti di attrito lineare (x,y,z,p,q,r)
%   DNL  = coefficienti di attrito quadratico (x,y,z,p,q,r)
%   dF   = W - B                       (forza verticale netta, entra in G(3))
%   w    = W*r_com - B*r_cob  (3x1)    (momento idrostatico, entra in G(4:6))
%
% Ipotesi: r_com = 0 e matrici diagonali nel body frame (come in params_rov.m).
q = q(:); qd = qd(:); v = v(:); a = a(:);
[R, T, dR, dT] = kin_maps(q); %#ok<ASGLU>
Lam  = blkdiag(R.', T);
dLam = zeros(6,6,3);
for k = 1:3
    dLam(:,:,k) = blkdiag(dR(:,:,k).', dT(:,:,k));
end
nu = Lam*qd;

Y = zeros(6,22);
for i = 1:6
    E = zeros(6); E(i,i) = 1;
    dM = zeros(6,6,6);
    for k = 1:3
        dM(:,:,3+k) = dLam(:,:,k).'*E*Lam + Lam.'*E*dLam(:,:,k);
    end
    Gam = 0.5*(dM + permute(dM,[1 3 2]) - permute(dM,[3 1 2]));   % Christoffel
    Ci  = reshape(reshape(Gam,36,6)*qd, 6, 6);
    Mi  = Lam.'*E*Lam;
    Y(:,i)    = Mi*a + Ci*v;                  % inerzia effettiva i
    ei        = Lam(i,:).';
    Y(:,6+i)  = ei*nu(i);                     % attrito lineare i
    Y(:,12+i) = ei*abs(nu(i))*nu(i);          % attrito quadratico i
end
Y(3,19) = 1;                                   % dF
for j = 1:3
    for k = 1:3
        Y(3+k, 19+j) = dR(3,j,k);              % w_j
    end
end
end