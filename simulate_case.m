function L = simulate_case(q,c,t,target,dist,events,rC50,solveAt)
%SIMULATE_CASE One closed-loop case: virtual patient q, controller config c.
%   target: BIS target per sample; dist: n-by-3 stimulation [BIS MAP HR] or [];
%   events: instrument events or [] (blind); rC50: true C50P over the
%   patient's value as a function of t (s). The NMPC is solved every Tc,
%   right after each event and at the optional times solveAt (s).
if nargin < 8, solveAt = []; end
rng(1701+q.pid,'twister');
pc = c;                                           % the patient's own constants
pc.beta = q.beta; pc.C50R = q.C50R; pc.gPMAP = q.gPMAP; pc.gRHR = q.gRHR;
pth = [q.C50P; q.gamma; q.MAP0; q.HR0; pc.gPMAP; pc.gRHR; 0; 0; 0];
n = numel(t);
p = pk(q.demo,c);
x = struct('prop',zeros(4,1),'remi',zeros(4,1),'ceN',0);
mpc = NMPC(c); est = []; u = [0 0 0]; hact = c.Tc;
noise = randn(n,3).*c.noise;
known = ~isempty(events);
L = struct('t',t,'y',zeros(n,3),'u',zeros(n,3),'th',zeros(n,9), ...
    'CeP',zeros(n,1),'CeR',zeros(n,1),'C50Ptrue',q.C50P*ones(n,1),'solve',false(n,1));
for k = 1:n
    [x,CeP,CeR] = pkstep(x,p,u,c.Ts,pc);
    thk = pth; thk(1) = pth(1)*rC50(t(k));
    y = model(CeP,CeR,x.ceN,thk,pc);                % noise-free plant output
    if ~isempty(dist), y = y + dist(k,:)'; end
    ym = y + noise(k,:)';                           % measurement
    if isempty(est), est = Estimator(q.demo,c,ym,known); end
    evk = {};
    if known, tE = [events.t]; evk = {events(tE > t(k)-c.Ts/2 & tE <= t(k)+c.Ts/2).type}; end
    s = est.update(ym,u,evk);
    L.y(k,:) = y'; L.u(k,:) = u; L.th(k,:) = s.theta';
    L.CeP(k) = CeP; L.CeR(k) = CeR; L.C50Ptrue(k) = thk(1);
    hact = hact + c.Ts;
    forced = any(solveAt > t(k)-c.Ts/2 & solveAt <= t(k)+c.Ts/2);
    if k < n && (hact >= c.Tc || ~isempty(evk) || forced)
        u = mpc.compute(t(k),s,u,target(k));
        hact = 0; L.solve(k) = true;
    end
end
end
