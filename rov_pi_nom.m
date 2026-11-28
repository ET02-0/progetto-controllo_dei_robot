function [pin, names] = rov_pi_nom(p)
% ROV_PI_NOM  Vettore dei 22 parametri nominali associato a rov_regressor
%   pi = [ meff(6); DL(6); DNL(6); dF; w(3) ]
meff = diag(blkdiag(p.m*eye(3), p.I) + p.MA);
w    = p.W*p.r_com - p.B*p.r_cob;
pin  = [meff; diag(p.DL); diag(p.DNL); p.W - p.B; w];
names = {'mx','my','mz','Jx','Jy','Jz', ...
         'DLx','DLy','DLz','DLp','DLq','DLr', ...
         'DQx','DQy','DQz','DQp','DQq','DQr', ...
         'dF','wx','wy','wz'};
end