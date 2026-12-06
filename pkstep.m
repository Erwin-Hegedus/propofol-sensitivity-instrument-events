function [x,CeP,CeR] = pkstep(x,p,u,dt,c)
%PKSTEP Advance the PK states and the noradrenaline effect site by dt (Ts or Tc).
%   CeP in mg/L, CeR in ng/mL.
if dt == c.Ts
    x.prop = p.prop.A*x.prop + p.prop.B*u(1);
    x.remi = p.remi.A*x.remi + p.remi.B*u(2);
else
    x.prop = p.prop.Ac*x.prop + p.prop.Bc*u(1);
    x.remi = p.remi.Ac*x.remi + p.remi.Bc*u(2);
end
x.prop = max(x.prop,0);
x.remi = max(x.remi,0);
a = exp(-dt/c.norTau);
x.ceN = max(0, a*x.ceN + (1-a)*u(3));
CeP = x.prop(4);
CeR = 1000*x.remi(4);
end
