function L = pick_case(R,scenario,profile,estimator,amp,ctrl,check)
%PICK_CASE Trace of one case of RUN_PAPER from a loaded patient file R.
%   ctrl defaults to 'personalized' and check to '' (main grid).
if nargin < 6, ctrl = 'personalized'; end
if nargin < 7, check = ''; end
k = strcmp({R.cases.scenario},scenario) & strcmp({R.cases.profile},profile) & ...
    strcmp({R.cases.estimator},estimator) & [R.cases.amp] == amp & ...
    strcmp({R.cases.ctrl},ctrl) & strcmp({R.cases.check},check);
assert(nnz(k) == 1,'pick_case: no unique case');
L = R.L{k};
end
