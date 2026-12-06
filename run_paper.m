function run_paper(pids)
%RUN_PAPER Simulate every case of the paper and save the traces per patient
%   in results/pid_NNN.mat (CASES and their traces L). A patient already saved
%   is skipped. Each case holds BIS 50 for 57 min under the stimulation of
%   STIMULATION, scaled to the amplitude, with the BIS and MAP entries of the
%   jump covariance scaled with it (Sec. 3.3).
%   Main grid, personalized controller: scenario (constant C50P, x1.8 at
%   15 min, haemorrhage) x profile (realistic, varied) x estimator (dBIS walk,
%   log r walk, events) x amplitude (20, 10, 5, 1.13 BIS).
%   Checks: population controller without and with events; no stimulation;
%   jump covariance kept at 20 BIS; NMPC also solved at the event times
%   without events; haemorrhage with events run to 75 min.
here = fileparts(mfilename('fullpath'));
load(fullfile(here,'cohort.mat'),'patients');
if nargin < 1, pids = [patients.pid]; end
out = fullfile(here,'results'); if ~isfolder(out), mkdir(out); end
cases = paper_cases();
for q = patients(ismember([patients.pid],pids))
    f = fullfile(out,sprintf('pid_%03d.mat',q.pid));
    if isfile(f), continue; end
    tic; L = cell(size(cases));
    for k = 1:numel(cases), L{k} = run_case(q,cases(k)); end
    save(f,'q','cases','L');
    fprintf('pid %2d done in %.0f s\n',q.pid,toc);
end
end

function cases = paper_cases()
C = @(s,p,e,a,ctrl,check) struct('scenario',s,'profile',p,'estimator',e, ...
    'amp',a,'ctrl',ctrl,'check',check);
cases = C('','','',0,'','');  cases(1) = [];
prof = {'realistic','varied'}; est = {'dBIS walk','log r walk','events'};
for a = [20 10 5 1.13]
    for s = {'constant','step','haemorrhage'}, for p = prof, for e = est
        cases(end+1) = C(s{1},p{1},e{1},a,'personalized',''); %#ok<AGROW>
    end, end, end
end
for e = {'dBIS walk','events'}                    % time below BIS 40
    cases(end+1) = C('constant','realistic',e{1},20,'population',''); %#ok<AGROW>
end
for ctrl = {'population','personalized'}          % the event solves without the events
    cases(end+1) = C('constant','realistic','dBIS walk',20,ctrl{1},'extra solves'); %#ok<AGROW>
end
cases(end+1) = C('constant','realistic','log r walk',20,'personalized','no stimulation');
for a = [20 1.13]                                 % leakage reference
    cases(end+1) = C('constant','realistic','events',a,'personalized','no stimulation'); %#ok<AGROW>
end
for a = [10 5 1.13]                               % event model that does not know the amplitude
    for s = {'constant','step'}, for p = prof
        cases(end+1) = C(s{1},p{1},'events',a,'personalized','covariance at 20 BIS'); %#ok<AGROW>
    end, end
end
for p = prof                                      % recovery after the off event
    cases(end+1) = C('haemorrhage',p{1},'events',20,'personalized','75 min'); %#ok<AGROW>
end
end

function L = run_case(q,k)
c = config(k.ctrl); s = k.amp/20;
if ~strcmp(k.check,'covariance at 20 BIS'), c.sdEvent(1:2) = s*c.sdEvent(1:2); end
t = (0:57*60)'; if strcmp(k.check,'75 min'), t = (0:75*60)'; end
g = 50*ones(size(t));
[d,evs] = stimulation(t,k.profile,q.pid);
d(:,2) = q.mapRatio*d(:,1);                       % patient-specific MAP response
d = s*d;
if strcmp(k.check,'no stimulation'), d(:) = 0; end
switch k.estimator
    case 'dBIS walk',  ev = [];
    case 'log r walk', ev = struct('t',inf,'type','on');   % model (11), no event ever fires
    case 'events',     ev = evs;
end
solveAt = []; if strcmp(k.check,'extra solves'), solveAt = [evs.t]; end
switch k.scenario
    case 'constant',    rC50 = @(t) 1;
    case 'step',        rC50 = @(t) 1.8^(t >= 900);
    case 'haemorrhage', rC50 = @(t) 1.3^(-min(max(t-1560,0),1800)/1800);
end
L = simulate_case(q,c,t,g,d,ev,rC50,solveAt);
end
