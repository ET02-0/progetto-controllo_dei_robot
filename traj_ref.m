function [qr, dqr, ddqr] = traj_ref(t, tp)
% TRAJ_REF  Traiettoria di riferimento: ispezione elicoidale di un pilone sommerso
%
%   Il veicolo orbita attorno all'asse del pilone (x=y=0) a raggio R(sigma), scendendo
%   lentamente, con la prua rivolta verso il pilone (camera). Con tp.rich = 1 si
%   aggiungono: respiro radiale (surge), oscillazione verticale (heave), ventaglio di
%   yaw e roll/pitch piu' rapidi, per eccitare tutti i parametri del regressore.
%
%   Partenza da fermo: tempo deformato con smootherstep (sigma, dsigma, ddsigma continui)
%       q_r(t) = f(sigma(t)),  dq_r = f' dsigma,  ddq_r = f'' dsigma^2 + f' ddsigma
Tr = tp.Tramp;
if t < Tr
    u   = t/Tr;
    s   = Tr*(u^6 - 3*u^5 + 2.5*u^4);
    sd  = 6*u^5 - 15*u^4 + 10*u^3;
    sdd = (30*u^4 - 60*u^3 + 30*u^2)/Tr;
else
    s = 0.5*Tr + (t - Tr);  sd = 1;  sdd = 0;
end
w = tp.w;
% --- raggio e derivate rispetto a sigma ---
R  = tp.R0 + tp.Ar*sin(tp.Or*s);
R1 = tp.Ar*tp.Or*cos(tp.Or*s);
R2 = -tp.Ar*tp.Or^2*sin(tp.Or*s);
c = cos(w*s);  sn = sin(w*s);
x  = R*c;                         y  = R*sn;
x1 = R1*c - R*w*sn;               y1 = R1*sn + R*w*c;
x2 = R2*c - 2*R1*w*sn - R*w^2*c;  y2 = R2*sn + 2*R1*w*c - R*w^2*sn;
% --- quota ---
z  = tp.z0 - tp.vz*s + tp.Az*sin(tp.Oz*s);
z1 = -tp.vz + tp.Az*tp.Oz*cos(tp.Oz*s);
z2 = -tp.Az*tp.Oz^2*sin(tp.Oz*s);
% --- orientazione ---
Ap = tp.Aphi;   Op = tp.Ophi;
At = tp.Atheta; Ot = tp.Otheta; bt = tp.btheta;
Ay = tp.Apsi;   Oy = tp.Opsi;
f  = [x; y; z; Ap*sin(Op*s); At*sin(Ot*s + bt); w*s + pi + Ay*sin(Oy*s)];
f1 = [x1; y1; z1; Ap*Op*cos(Op*s); At*Ot*cos(Ot*s + bt); w + Ay*Oy*cos(Oy*s)];
f2 = [x2; y2; z2; -Ap*Op^2*sin(Op*s); -At*Ot^2*sin(Ot*s + bt); -Ay*Oy^2*sin(Oy*s)];

qr   = f;
dqr  = f1*sd;
ddqr = f2*sd^2 + f1*sdd;
end