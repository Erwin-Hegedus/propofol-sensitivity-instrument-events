function e = c50_error(L,scenario)
%C50_ERROR Estimation error of Sec. 4.3 in percent, the geometric mean
%   deviation of the C50P estimate from the true value, from 26 min (from
%   15 min for the step between stimulations).
from = 26*60; if strcmp(scenario,'step'), from = 15*60; end
w = L.t >= from;
e = 100*(exp(mean(abs(log(L.th(w,1)./L.C50Ptrue(w)))))-1);
end
