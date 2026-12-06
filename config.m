function c = config(controller)
%CONFIG Constants of the patient model, the NMPC and the EKF.
%   controller: 'population' (default) or 'personalized'. The two differ only
%   in the prior variance of log r and log(gamma/gamma_bar).

% population PD and haemodynamic model
c.C50P = 1.5626;  c.gamma = 2.7245;  c.beta = 0.8;   % mg/L, -, -
c.C50R = 19.3;    c.E0 = 93;         c.BISmin = 30;  % ng/mL, BIS, BIS
c.MAP0 = 92.1145; c.gPMAP = -5.5262;                 % mmHg, mmHg per mg/L
c.HR0  = 66.3020; c.gRHR  = -0.4726;                 % bpm, bpm per ng/mL
c.norSlope = 222; c.norSlopeHR = -10; c.norDoseMax = 0.20; c.norTau = 69;
c.cProp = 20; c.cRemi = 0.02;                        % pump concentrations, mg/mL
c.noise = [3 3 3];                                   % sd of BIS, MAP, HR

% timing and targets
c.Ts = 1; c.Tc = 15; c.horizon = 120; c.blocks = 4;  % s, s, s, input blocks
c.BISref = 50; c.BISband = 70; c.riseTime = 85;      % induction reference
c.BISfloor = 40; c.MAPfloor = 65; c.MAPcrit = 55;
c.HRfloorFrac = 0.70; c.HRcritFrac = 0.60;
c.CeRmax = 8; c.CeRslack = 2;                        % ng/mL

% inputs: propofol mL/h, remifentanil mL/h, noradrenaline ug/kg/min
c.uMin = [0 0 0]; c.uMax = [1000 420 0.20]; c.duMax = [25 40 0.05];
c.propCap = 0.30; c.remiCap = 2.0;                   % mg/kg/min, ug/kg/min

% NMPC cost, eq. (5)
c.w.BIS = 1.0; c.w.MAP = 0.08;
c.w.u  = ([0.03 0.05 1.00]/10).^2;
c.w.du = ([0.25 0.25 0.25]/10).^2;
c.slackPen = 1e6;

% EKF; state z = [log r, log(gamma/gamma_bar), drive, MAP0, HR0, gPMAP,
% log gRHR, dBIS, dMAP, dHR]. States 3 to 7 have zero variance and stay fixed.
priorVar = [0 0];
if nargin > 0 && strcmp(controller,'personalized'), priorVar = [0.1534 0.1129]; end
c.priorVar = priorVar;
c.priorDist = 2.5e-3*[1 1 1];
c.qOut = 2.5e-3;                                     % random walk of each disturbance
H50 = 1 - (c.BISref-c.BISmin)/(c.E0-c.BISmin);
c.qC50P = c.qOut/((c.E0-c.BISmin)*H50*(1-H50)*c.gamma)^2;   % same settling in BIS
c.sdEvent = [20 10 10];                              % jump at on/change
c.dSlowTau = 1800;                                   % slow part of dBIS, for the floor
c.infoWindow = 120; c.minRatio = 1.0; c.relThresh = 0.01;   % information projection
c.bounds.C50P = [0.7 8.5]; c.bounds.gamma = [1.3 5.0];
c.bounds.MAP0 = [50 110];  c.bounds.HR0 = [40 120];
c.bounds.gPMAP = [-12 0];  c.bounds.gRHR = [-4 -0.005];
c.bounds.dBIS = 40; c.bounds.dMAP = 30; c.bounds.dHR = 25;
end
