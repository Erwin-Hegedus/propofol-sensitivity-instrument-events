function [y,H] = model(CeP,CeR,ceN,th,c)
%MODEL BIS (eq. 1, Bouillon interaction), MAP and HR for th = [C50P; gamma;
%   MAP0; HR0; gPMAP; gRHR; dBIS; dMAP; dHR]. H is the normalized drug effect.
uP = CeP./max(th(1),eps);
uR = CeR./max(c.C50R,eps);
s  = uP + uR + eps;
u50 = max(0.01, 1 - c.beta.*(uR./s).*(uP./s));
g  = (s./u50).^th(2);
H  = g./(1+g);
d  = min(ceN, c.norDoseMax);
y = [ min(100,max(0, c.BISmin + (c.E0-c.BISmin).*(1-H) + th(7))); ...
      th(3) + th(5).*CeP + c.norSlope*d + th(8); ...
      th(4) + th(6).*CeR + c.norSlopeHR*d + th(9) ];
end
