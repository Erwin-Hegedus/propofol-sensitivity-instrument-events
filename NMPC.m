classdef NMPC < handle
%NMPC Offset-free nonlinear MPC: cost (3), soft floors on BIS, MAP, HR and a
%   remifentanil limit, input blocks, fmincon SQP with warm start.

    properties
        c; warm; tau; opts; memo
    end

    methods
        function o = NMPC(c)
            o.c = c;
            o.warm = repmat([30 15 0],c.blocks,1);
            o.tau = c.riseTime/log((c.E0-c.BISref)/(c.BISband-c.BISref));  % 111 s
            o.opts = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
                'MaxIterations',60,'OptimalityTolerance',1e-3);
        end

        function [u,info] = compute(o,t,s,uPrev,target)
            c = o.c; B = c.blocks;
            hi = c.uMax;
            hi(1) = min(hi(1), c.propCap*s.p.weight*60/c.cProp);
            hi(2) = min(hi(2), c.remiCap*s.p.weight*60/(1000*c.cRemi));
            lo = c.uMin; span = hi-lo; span(span<=0) = 1;
            ctx = o.context(t,s,span,lo,uPrev,target);
            o.memo = struct('z',[],'out',{{}});
            z0 = (reshape(o.warm',[],1)-repmat(lo(:),B,1))./repmat(span(:),B,1);
            z0 = [min(1,max(0,z0)); zeros(4,1)];               % inputs, then 4 slacks
            [A,b] = moves((uPrev(:)-lo(:))./span(:), c.duMax(:)./span(:), B);
            A = [A zeros(size(A,1),4)];
            [z,~,flag] = fmincon(@(z)o.cost(z,ctx), z0, A, b, [], [], ...
                zeros(3*B+4,1), ones(3*B+4,1), @(z)o.limits(z,ctx), o.opts);
            ok = all(isfinite(z)) && (flag > 0 || o.viol(z,ctx) <= o.viol(z0,ctx));
            if ~ok, z = z0; end
            z = min(1,max(0,z));
            U = o.unpack(z,ctx);
            o.warm = [U(2:end,:); U(end,:)];
            u = U(1,:);
            info = struct('exitflag',flag,'ref',ctx.ref(1));
        end
    end

    methods (Access = private)
        function ctx = context(o,t,s,span,lo,uPrev,target)
            c = o.c;
            ctx.N = round(c.horizon/c.Tc); ctx.per = ceil(ctx.N/c.blocks);
            ctx.B = c.blocks; ctx.span = span; ctx.lo = lo; ctx.uPrev = uPrev(:)';
            ctx.x = s.x; ctx.p = s.p; ctx.th = s.theta;
            ctx.ref = target + (c.E0-target)*exp(-(t+(1:ctx.N)'*c.Tc)/o.tau);
            ctx.HRfloor = c.HRfloorFrac*s.theta(4);
            % the BIS floor is tightened by the recently arrived part of dBIS
            % (dBIS minus its slow average)
            ctx.dTrans = max(0, s.theta(7) - s.dSlow);
            ctx.dlt = [c.BISfloor-c.BISmin, c.MAPfloor-c.MAPcrit, ...
                       (c.HRfloorFrac-c.HRcritFrac)*s.theta(4), c.CeRslack];
        end

        function [Y,U,Rc] = predict(o,z,ctx)
            zu = z(1:3*ctx.B);
            if isequal(zu,o.memo.z), [Y,U,Rc] = o.memo.out{:}; return; end
            c = o.c; U = o.unpack(z,ctx); x = ctx.x; th = ctx.th;
            Y = zeros(ctx.N,3); Rc = zeros(ctx.N,1);
            for k = 1:ctx.N
                j = min(ctx.B,ceil(k/ctx.per));
                [x,CeP,CeR] = pkstep(x,ctx.p,U(j,:),c.Tc,c);
                Rc(k) = CeR;
                Y(k,:) = model(CeP,CeR,x.ceN,th,c)';
            end
            o.memo = struct('z',zu,'out',{{Y,U,Rc}});
        end

        function J = cost(o,z,ctx)
            c = o.c; [Y,U] = o.predict(z,ctx);
            J = c.w.BIS*sum(((Y(:,1)-ctx.ref)/10).^2) + c.w.MAP*sum(((Y(:,2)-80)/10).^2);
            for j = 1:ctx.B
                n = nnz(min(ctx.B,ceil((1:ctx.N)/ctx.per)) == j);
                J = J + n*sum(c.w.u.*(U(j,:)./c.uMax).^2);
                if j == 1, prev = ctx.uPrev; else, prev = U(j-1,:); end
                J = J + sum(c.w.du.*((U(j,:)-prev)./c.duMax).^2);
            end
            J = J + c.slackPen*sum(z(3*ctx.B+1:end).^2);
        end

        function [g,geq] = limits(o,z,ctx)
            c = o.c; [Y,~,Rc] = o.predict(z,ctx);
            sl = z(3*ctx.B+1:end)'.*ctx.dlt;
            g = [ c.BISfloor + ctx.dTrans - Y(:,1) - sl(1); ...
                  c.MAPfloor - Y(:,2) - sl(2); ...
                  ctx.HRfloor - Y(:,3) - sl(3); ...
                  Rc - c.CeRmax - sl(4) ];
            geq = [];
        end

        function v = viol(o,z,ctx)
            if ~all(isfinite(z)), v = inf; return; end
            v = max([0; o.limits(z,ctx)]);
        end

        function U = unpack(~,z,ctx)
            U = reshape(z(1:3*ctx.B),3,ctx.B)';
            U = repmat(ctx.lo,ctx.B,1) + U.*repmat(ctx.span,ctx.B,1);
        end
    end
end

function [A,b] = moves(u0,du,B)
% |u_j - u_{j-1}| <= duMax in normalized coordinates.
A = zeros(6*B,3*B); b = zeros(6*B,1); r = 0;
for j = 1:B
    for i = 1:3
        col = 3*(j-1)+i;
        r = r+1; A(r,col) = 1;
        if j == 1, b(r) = u0(i)+du(i); else, A(r,col-3) = -1; b(r) = du(i); end
        r = r+1; A(r,col) = -1;
        if j == 1, b(r) = -u0(i)+du(i); else, A(r,col-3) = 1; b(r) = du(i); end
    end
end
end
