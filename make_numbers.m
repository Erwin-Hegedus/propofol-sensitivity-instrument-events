function make_numbers
%MAKE_NUMBERS Every number of the paper that comes from the model or the
%   simulations, by section, from cohort.mat and the traces of RUN_PAPER.
%   Errors in percent (C50_ERROR), medians over patients; "better" counts the
%   patients with a lower error. Prints and writes results/numbers.txt.
here = fileparts(mfilename('fullpath')); c = config();
fid = fopen(fullfile(here,'results','numbers.txt'),'w'); cleanup = onCleanup(@() fclose(fid));
say = @(varargin) print2(fid,varargin{:});
f = dir(fullfile(here,'results','pid_*.mat'));
R = arrayfun(@(x) load(fullfile(x.folder,x.name)),f);
N = numel(R); prof = {'realistic','varied'}; est = {'dBIS walk','log r walk','events'};
amps = [20 10 5 1.13]; scen = {'constant','step','haemorrhage'};
E = @(varargin) arrayfun(@(r) c50_error(pick_case(r,varargin{:}),varargin{1}),R);
B40 = @(from,varargin) arrayfun(@(r) below40(pick_case(r,varargin{:}),from),R);
Tr = @(fun,varargin) arrayfun(@(r) fun(pick_case(r,varargin{:})),R);

say('== Sec. 2, cohort\n');
load(fullfile(here,'cohort.mat'),'patients');
r = [patients.C50P]/c.C50P; g = [patients.gamma];
say('r from %.2f to %.2f, %d patients with r < 1, gamma from %.1f to %.1f\n',min(r),max(r),nnz(r<1),min(g),max(g));
H50 = (c.E0-c.BISref)/(c.E0-c.BISmin); uP = (H50/(1-H50))^(1/c.gamma);
uR = 3/c.C50R; th = uR/(uP+uR);
say('3 ng/mL remifentanil at BIS 50 raises U by a factor %.2f\n',(uP+uR)/(1-c.beta*th*(1-th))/uP);

say('\n== Sec. 3.1 and 3.2, model\n');
a = @(H) (c.E0-c.BISmin)*c.gamma*H.*(1-H);
u = uP*linspace(0.8,1.2,1001)'; H = u.^c.gamma./(1+u.^c.gamma);
M = [ones(size(u)) a(H) -a(H).*log(u)]; M = M./vecnorm(M);
say('H at BIS 50 %.2f, a %.0f, slope to log gamma %.0f\n',H50,a(H50),-a(H50)*log(uP));
say('+-20%% concentration: condition number %.0f, cosine of the first two columns %.2f\n',cond(M),M(:,1)'*M(:,2));
Hb = @(bis) (c.E0-bis)/(c.E0-c.BISmin); uo = @(bis) (Hb(bis)/(1-Hb(bis)))^(1/c.gamma);
say('BIS 47 -> 39 at constant concentration: C50P down %.2f-fold\n',uo(39)/uo(47));

say('\n== Sec. 3.2, Fig. 2 (patient 41) and drug-only BIS\n');
P41 = R(arrayfun(@(x) x.q.pid,R) == 41);
for e = {'dBIS walk','events'}
    L = pick_case(P41,'constant','realistic',e{1},20); d = L.th(:,7);
    k90 = find(L.t >= 594 & d >= 18,1);
    say('%s: d_BIS reached 90%% of 20 BIS %d s after the on event, %.1f BIS at 12 min\n',e{1},L.t(k90)-594,d(L.t == 720));
end
for A = amps
    ob = Tr(@(L) median(50-L.th(L.t >= 1680 & L.t < 3360,7)),'haemorrhage','realistic','events',A);
    say('%g BIS: drug-only BIS during the sustained stimulation %.0f\n',A,median(ob));
    if A == 20, say('  a(H) at it over a(H) at BIS 50 %.2f, variance ratio %.2f\n',a(Hb(median(ob)))/a(H50),(a(Hb(median(ob)))/a(H50))^2); end
end

say('\n== Sec. 3.3, constant sensitivity, 20 BIS\n');
for p = prof, say('%s: error without events %.0f%%, with events %.0f%%\n',p{1},median(E('constant',p{1},'dBIS walk',20)),median(E('constant',p{1},'events',20))); end
bp = B40(600,'constant','realistic','dBIS walk',20,'population'); bq = B40(600,'constant','realistic','dBIS walk',20);
say('time below 40 without events: population %.0f s, personalized %.0f s, personalized more in %d of %d\n',median(bp),median(bq),nnz(bq > bp),N);
say('with events: population %.0f s, personalized %.0f s\n',median(B40(600,'constant','realistic','events',20,'population')),median(B40(600,'constant','realistic','events',20)));
A60 = @(varargin) Tr(@(L) nnz(L.y(L.t >= 600,1) > 60),varargin{:});
say('time above 60 without events: population %.0f s, personalized %.0f s; with events: %.0f s, %.0f s\n', ...
    median(A60('constant','realistic','dBIS walk',20,'population')),median(A60('constant','realistic','dBIS walk',20)), ...
    median(A60('constant','realistic','events',20,'population')),median(A60('constant','realistic','events',20)));
say('without events, solved at the event times: population %.0f s, personalized %.0f s\n', ...
    median(B40(600,'constant','realistic','dBIS walk',20,'population','extra solves')),median(B40(600,'constant','realistic','dBIS walk',20,'personalized','extra solves')));

say('\n== Sec. 3.3, change between stimulations, 20 BIS\n');
for p = prof
    ee = E('step',p{1},'events',20); ew = E('step',p{1},'log r walk',20);
    say('%s: events %.0f%%, log r walk %.0f%% (events better in %d of %d), dBIS walk %.0f%%\n',p{1},median(ee),median(ew),nnz(ee < ew),N,median(E('step',p{1},'dBIS walk',20)));
end
L = pick_case(P41,'step','realistic','events',20); k3 = find(L.t >= 900 & abs(L.th(:,1)./L.C50Ptrue-1) < 0.03,1);
say('patient 41: within 3%% by %.1f min with events, %.2f ug/mL at the end without events\n',L.t(k3)/60,pick_case(P41,'step','realistic','dBIS walk',20).th(end,1));

say('\n== Sec. 3.3, haemorrhage, 20 BIS\n');
fold = @(L,x) x(L.t == 3420)/x(L.t == 1560);
L = pick_case(P41,'haemorrhage','realistic','events',20);
say('true C50P x%.2f from 26 to 57 min\n',fold(L,L.C50Ptrue));
for p = prof
    e = cell2mat(cellfun(@(m) E('haemorrhage',p{1},m,20),est,'UniformOutput',false));
    fo = cellfun(@(m) median(Tr(@(L) fold(L,L.th(:,1)),'haemorrhage',p{1},m,20)),est);
    say('%s: dBIS walk %.0f%%, log r walk %.0f%%, events %.0f%% (better in %d and %d of %d)\n',p{1},median(e),nnz(e(:,3) < e(:,1)),nnz(e(:,3) < e(:,2)),N);
    say('  estimate from 26 to 57 min: x%.2f, x%.2f, x%.2f; BIS below 40 from 26 min: %.0f, %.0f, %.0f s\n',fo, ...
        cellfun(@(m) median(B40(1560,'haemorrhage',p{1},m,20)),est));
end
tt = 1560:3420; lr = log(1.3)*min(max(tt-1560,0),1800)/1800;
say('an estimate held at its correct value from 26 min: error %.1f%%\n',100*(exp(mean(lr))-1));
dev = @(L,T) 100*(L.th(L.t == T,1)/L.C50Ptrue(L.t == T)-1);
for p = prof, for m = est
    d1 = Tr(@(L) dev(L,3359),'haemorrhage',p{1},m{1},20); d2 = Tr(@(L) dev(L,3420),'haemorrhage',p{1},m{1},20);
    say('%s, %s: estimate over true - 1 just before the off event %.0f%% (IQR %.0f%% to %.0f%%), at 57 min %.0f%%\n', ...
        p{1},m{1},median(d1),prctile(d1,25),prctile(d1,75),median(d2));
end, end
for p = prof
    rr = arrayfun(@(T) median(Tr(@(L) L.th(L.t == T,1)/L.C50Ptrue(L.t == T),'haemorrhage',p{1},'events',20,'personalized','75 min')),[3354 3600 3900 4500]);
    say('%s, run to 75 min: estimate over true at 55.9, 60, 65, 75 min: %.2f, %.2f, %.2f, %.2f\n',p{1},rr);
end

say('\n== Sec. 3.3, amplitudes (realistic profile), errors in %% at 20, 10, 5, 1.13 BIS\n');
for s = scen
    say('%s\n',s{1}); med = zeros(3,4);
    for m = 1:3, med(m,:) = arrayfun(@(A) median(E(s{1},'realistic',est{m},A)),amps); say('  %-10s %6.1f %6.1f %6.1f %6.1f\n',est{m},med(m,:)); end
    say('  worst over amplitudes: %.0f%%, %.0f%%, %.0f%%; events better than log r walk at 1.13 BIS in %d of %d\n', ...
        max(med,[],2),nnz(E(s{1},'realistic','events',1.13) < E(s{1},'realistic','log r walk',1.13)),N);
end
for A = [20 1.13]
    es = E('constant','realistic','events',A); e0 = E('constant','realistic','events',A,'personalized','no stimulation');
    say('%g BIS: events %.0f%% with and %.0f%% without stimulation, stimulation raised the error in %d of %d\n',A,median(es),median(e0),nnz(es > e0),N);
end
say('1.13 BIS: log r walk, stimulation raised the error in %d of %d\n',nnz(E('constant','realistic','log r walk',1.13) > E('constant','realistic','log r walk',20,'personalized','no stimulation')),N);
dm = 0; dc = 0;
for A = [10 5 1.13], for s = {'constant','step'}, for p = prof
    em = E(s{1},p{1},'events',A); eb = E(s{1},p{1},'events',A,'personalized','covariance at 20 BIS'); ew = E(s{1},p{1},'log r walk',A);
    dm = max(dm,abs(median(eb)-median(em))); dc = max(dc,abs(nnz(eb < ew)-nnz(em < ew)));
end, end, end
say('covariance at 20 BIS: median errors changed by at most %.1f points, counts against the log r walk by at most %d\n',dm,dc);
for s = {'constant','step'}
    eb = E(s{1},'realistic','events',1.13,'personalized','covariance at 20 BIS'); ew = E(s{1},'realistic','log r walk',1.13);
    say('covariance at 20 BIS, 1.13 BIS, %s: events %.1f%%, log r walk %.1f%%, events better in %d of %d\n',s{1},median(eb),median(ew),nnz(eb < ew),N);
end
say('covariance at 20 BIS, 1.13 BIS: stimulation raised the error in %d of %d\n', ...
    nnz(E('constant','realistic','events',1.13,'personalized','covariance at 20 BIS') > E('constant','realistic','events',20,'personalized','no stimulation')),N);
end

function print2(fid,varargin)                     % to the screen and to numbers.txt
fprintf(varargin{:}); fprintf(fid,varargin{:});
end

function n = below40(L,from)
n = nnz(L.y(L.t >= from,1) < 40);                 % noise-free BIS, 1 s samples
end
