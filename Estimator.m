classdef Estimator < handle
%ESTIMATOR EKF with output disturbances, optional C50P/gamma estimation, the
%   information-subspace projection and the event-based disturbance model.
%   z = [log r, log(gamma/gamma_bar), drive, MAP0, HR0, gPMAP, log gRHR,
%   d0 (3), s1 (3), s2 (3)]; states 3 to 7 have zero variance and stay fixed.
%   The output disturbance is d = d0 + s1 + s2: d0 is the slow baseline, s_j
%   the stimulation of one surgical action. At 'on' a free slot opens with a
%   jump of covariance sdEvent^2, at 'change' the newest open slot jumps, at
%   'off' the newest open slot is set to zero, since the stimulation ended.

    properties
        c; p; x; z; P; Q; F; ix; dSlow; slot; order
    end

    properties (Constant)
        S = {11:13, 14:16}
    end

    methods
        function o = Estimator(demo,c,y0,known)
            o.c = c; o.p = pk(demo,c);
            o.x = struct('prop',zeros(4,1),'remi',zeros(4,1),'ceN',0);
            o.z = [0; 0; 0; y0(2); y0(3); c.gPMAP; 0; zeros(9,1)];  % MAP0, HR0 measured awake
            o.P = diag([c.priorVar 0 0 0 0 0 c.priorDist zeros(1,6)]);
            o.Q = diag([0 0 0 0 0 0 0 c.qOut*[1 1 1] zeros(1,6)]);
            if known && c.priorVar(1) > 0        % eq. (11): the walk moves to log r
                o.Q(1,1) = c.qC50P; o.Q(8,8) = 0;
            end
            o.ix = find(diag(o.P)' > 0);
            o.F = zeros(numel(o.ix)); o.dSlow = 0;
            o.slot = [0 0]; o.order = [];        % 0 free, 1 open
        end

        function s = update(o,y,u,ev)
            c = o.c;
            [o.x,CeP,CeR] = pkstep(o.x,o.p,u,c.Ts,c);
            for e = 1:numel(ev), o.event(ev{e}); end
            th = o.theta();
            [yhat,H] = model(CeP,CeR,o.x.ceN,th,c);
            Hj = jacobian(CeP,CeR,H,th,c);
            Pm = o.P + o.Q;
            R = diag(c.noise.^2); y = y(:);
            if yhat(1) <= 0 || yhat(1) >= 100, Hj(1,:) = 0; end
            S = Hj*Pm*Hj' + R;
            K = (Pm*Hj')/S;
            dz = K*(y - yhat);
            I = eye(16);
            Pp = (I-K*Hj)*Pm*(I-K*Hj)' + K*R*K';
            [dz,Pp] = o.project(dz,Pp,Pm,Hj,R);
            o.z = o.z + dz; o.P = (Pp+Pp')/2;
            o.clamp();
            wS = exp(-c.Ts/c.dSlowTau);
            th = o.theta(); o.dSlow = wS*o.dSlow + (1-wS)*th(7);
            s = struct('theta',th,'x',o.x,'p',o.p,'dSlow',o.dSlow);
        end

        function th = theta(o)
            c = o.c; z = o.z;
            th = [c.C50P*exp(z(1)); c.gamma*exp(z(2)); z(4); z(5); z(6); ...
                  c.gRHR*exp(z(7)); z(8:10) + z(11:13) + z(14:16)];
        end
    end

    methods (Access = private)
        function event(o,type)
            sA = diag(o.c.sdEvent(:).^2);
            if strcmp(type,'on')
                j = find(o.slot == 0, 1);
                o.slot(j) = 1; o.order(end+1) = j;
                o.P(o.S{j},o.S{j}) = sA;
                return
            end
            if isempty(o.order), return; end
            j = o.order(end);
            if strcmp(type,'change')
                o.P(o.S{j},o.S{j}) = o.P(o.S{j},o.S{j}) + sA;
            else
                o.z(o.S{j}) = 0; o.P(o.S{j},:) = 0; o.P(:,o.S{j}) = 0;
                o.slot(j) = 0; o.order(end) = [];
            end
        end

        function [dz,P] = project(o,dz,P,Pm,H,R)
            % Keep the step in the directions supported by the information, forgotten with time constant infoWindow.
            ix = o.ix;
            w = exp(-o.c.Ts/o.c.infoWindow);
            o.F = w*o.F + H(:,ix)'*(R\H(:,ix));
            T = subspace(o.F,Pm(ix,ix),o.c.minRatio,o.c.relThresh);
            n = numel(o.z); Tf = eye(n); Tf(ix,ix) = T; I = eye(n);
            Pm(ix,ix) = (Pm(ix,ix)+Pm(ix,ix)')/2;
            dz = Tf*dz;
            P = Tf*P*Tf' + (I-Tf)*Pm*(I-Tf)';
            P = (P+P')/2;
        end

        function clamp(o)
            % Project the estimate onto the bounds in the P^-1 metric.
            b = o.c.bounds; c = o.c; db = [b.dBIS; b.dMAP; b.dHR];
            lo = [log(b.C50P(1)/c.C50P); log(b.gamma(1)/c.gamma); 0; b.MAP0(1); b.HR0(1); ...
                  b.gPMAP(1); log(min(abs(b.gRHR))/abs(c.gRHR)); -db; -db; -db];
            hi = [log(b.C50P(2)/c.C50P); log(b.gamma(2)/c.gamma); 1; b.MAP0(2); b.HR0(2); ...
                  b.gPMAP(2); log(max(abs(b.gRHR))/abs(c.gRHR)); db; db; db];
            n = numel(o.z);
            for pass = 1:3
                v = find(o.z < lo-1e-12 | o.z > hi+1e-12);
                if isempty(v), break; end
                A = zeros(numel(v),n); t = zeros(numel(v),1);
                for j = 1:numel(v)
                    A(j,v(j)) = 1; t(j) = min(hi(v(j)),max(lo(v(j)),o.z(v(j))));
                end
                S = A*o.P*A';
                if rcond(S) < 1e-12, o.z(v) = t; break; end
                o.z = o.z - ((o.P*A')/S)*(A*o.z - t);
            end
        end
    end
end

function J = jacobian(CeP,CeR,H,th,c)
% d[BIS;MAP;HR]/dz. Only the columns of estimated states matter.
uP = CeP/max(th(1),eps); uR = CeR/max(c.C50R,eps);
s = uP + uR + eps; t = uR/s;
u50 = max(0.01, 1 - c.beta*t*(1-t));
L = log(s/u50);
dL = -uP/s + c.beta*(1-2*t)*(uP*uR/s^2)/u50;
k = H*(1-H)*th(2); span = c.E0 - c.BISmin;
J = [ -span*k*dL, -span*k*L, 0, 0, 0, 0,   0;  ...
       0,          0,        0, 1, 0, CeP, 0;  ...
       0,          0,        0, 0, 1, 0,   th(6)*CeR ];
J = [J, eye(3), eye(3), eye(3)];
end

function T = subspace(F,P0,minRatio,relThresh)
% Prior-whitened directions with information >= minRatio and >= relThresh*max.
F = (F+F')/2; P0 = (P0+P0')/2;
[L,bad] = chol(P0,'lower');
if bad, T = zeros(size(P0)); return; end
S = L'*F*L; S = (S+S')/2;
[V,d] = eig(S,'vector');
d = max(0,real(d)); V = real(V);
mx = max(d);
if ~isfinite(mx) || mx <= 0, T = zeros(size(P0)); return; end
Vk = V(:,d >= minRatio & d >= relThresh*mx);
T = (L*(Vk*Vk'))/L;
end
