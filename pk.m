function p = pk(demo,c)
%PK Schnider (propofol) and Minto (remifentanil) three-compartment models with
%   effect site, discretised exactly (zero-order hold) at Ts and Tc.
age = demo.Age; wt = demo.Wt_kg; ht = demo.Ht_cm;
if startsWith(upper(string(demo.Sex)),"M")
    lbm = 1.1*wt - 128*(wt/ht)^2;
else
    lbm = 1.07*wt - 148*(wt/ht)^2;
end
lbm = min(wt,max(30,lbm));

prop = rates(4.27, max(5,18.9-0.391*(age-53)), 238, ...
    max(0.5,1.89+0.0456*(wt-77)-0.0681*(lbm-59)+0.0264*(ht-177)), ...
    max(0.2,1.29-0.024*(age-53)), 0.836, c.cProp);
remi = rates(max(1,5.1-0.0201*(age-40)+0.072*(lbm-55)), ...
    max(3,9.82-0.0811*(age-40)+0.108*(lbm-55)), 5.42, ...
    max(0.5,2.6-0.0162*(age-40)+0.0191*(lbm-55)), ...
    max(0.3,2.05-0.0301*(age-40)), ...
    max(0.01,0.076-0.00113*(age-40)), c.cRemi);
prop.ke0 = 0.456/60;
remi.ke0 = max(0.1,0.595-0.007*(age-40))/60;

[prop.A,prop.B]   = zoh(prop,c.Ts);  [remi.A,remi.B]   = zoh(remi,c.Ts);
[prop.Ac,prop.Bc] = zoh(prop,c.Tc);  [remi.Ac,remi.Bc] = zoh(remi,c.Tc);
p.prop = prop; p.remi = remi; p.weight = wt;
end

function q = rates(V1,V2,V3,CL,Q2,Q3,conc)
q = struct('V1',V1,'conc',conc,'k10',CL/V1/60,'k12',Q2/V1/60,'k21',Q2/V2/60, ...
    'k13',Q3/V1/60,'k31',Q3/V3/60);
end

function [Ad,Bd] = zoh(q,dt)
A = [-(q.k10+q.k12+q.k13), q.k21, q.k31, 0; q.k12, -q.k21, 0, 0; ...
      q.k13, 0, -q.k31, 0; q.ke0, 0, 0, -q.ke0];
B = [q.conc/3600/q.V1; 0; 0; 0];                 % input is pump rate in mL/h
M = expm([A B; zeros(1,5)]*dt);
Ad = M(1:4,1:4); Bd = M(1:4,5);
end
