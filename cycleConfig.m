function cfg = cycleConfig(varargin)
% CYCLECONFIG  Build a cycle configuration struct.
%
% The architecture is defined entirely by pressures, so there is no
% "topology" flag - where the extraction pressures sit relative to Prh IS
% the architecture. Stage 8 of designIteration.m tests six arrangements
% this way, as six pressure vectors and nothing else.
%
%   Pext    descending vector of extraction pressures, one per open FWH.
%           length(Pext) = number of feedwater heaters.
%   Prh     reheat pressure. Set to [] for no reheat.
%
% Baseline design: Prh coincides with Pext(1), so the HP turbine exhaust is
% also the extraction state feeding the high heater. Extraction happens
% BEFORE reheating at a shared pressure, such that we bleed the HP exhaust,
% not the reheated steam.
%
% Usage:    cfg = cycleConfig();                    % baseline
%           cfg = cycleConfig('Psg', 20000);         % override any field
%           cfg = cycleConfig('Pext', [3500 900 250], 'Prh', 3500);

% ===== Defaults ==========================================================
% This is the design that comes out of designIteration.m - see that file
% for where each number came from. Psg is a plotting limit, Prh sits on the
% high extraction so the two can share a turbine tap, and the extractions
% are placed by equal saturation temperature spacing. None of these are
% claimed optimal; they are rough but defensible, and runStudy.m is what
% goes looking for the optimum.
cfg.Psg    = 16000;         % steam generator pressure, kPa
cfg.Prh   = 3500;           % reheat pressure, kPa ([] = no reheat)
cfg.Pext  = [3500 300];     % extraction pressures, DESCENDING, kPa

% Condenser sits at the cold reservoir temperature plus an approach dT.
% The steam cannot condense AT the reservoir temperature: cooling water
% enters at ambient and leaves a few degrees warmer, and the condensing
% steam has to sit above that for heat to flow at all. 5 degC is our
% conservative reading of "a few degrees" and it keeps sigma_cond strictly
% positive. Setting it to 0 gives the internally reversible idealization,
% where sigma_cond comes out exactly zero but is not physical.
cfg.TL_C        = 25;       % cold reservoir, degC
cfg.dTapproach  = 5;        % condenser approach dT, degC
cfg.Tcond       = cfg.TL_C + cfg.dTapproach;

cfg.Tmax    = 620;          % superheater exit temp, degC (materials limit)
cfg.Trh     = 620;          % reheater exit temp, degC

cfg.eta_t   = 0.85;         % turbine isentropic efficiency
cfg.eta_p   = 0.85;         % pump isentropic efficiency

cfg.TH_C    = 1950;         % hot reservoir, degC
cfg.Wnet    = 150e3;        % required net power, kW

cfg.xmin      = 0.90;       % LP exhaust quality floor
cfg.pumpExact = true;       % true: h(P,s) lookup. false: vf*dP approximation

% Vapor dome width floor, kJ/kg-K. The assignment wants T-s, T-v and P-v
% diagrams showing the process crossing the dome, and the dome collapses to
% nothing as Psg approaches critical - sfg runs from 1.50 at 16 MPa down to
% 0.22 at 22 MPa. This is the narrowest crossing we are willing to draw,
% and it is what stops the optimizer running Psg straight to the critical
% point.
%
% This is a FIGURE requirement we imposed, not a thermodynamic limit. It
% lives here as one named number so we can change it and see what it costs.
cfg.sfgMin    = 1.0;

% ===== Overrides and derived values ======================================
% Apply the name/value pairs handed to the function call
for k = 1:2:numel(varargin)
    cfg.(varargin{k}) = varargin{k+1};
end

% Tcond can be set outright, or implied through TL_C and dTapproach. Only
% reassert it from those two if the caller did not override it directly.
if ~any(strcmp(varargin(1:2:end), 'Tcond'))
    cfg.Tcond = cfg.TL_C + cfg.dTapproach;
end

cfg.TH = cfg.TH_C + 273.15; % hot reservoir, kelvin
cfg.TL = cfg.TL_C + 273.15; % cold reservoir, kelvin

% Condenser pressure is not an independent variable - it is whatever the
% cold reservoir pins it to, so it gets derived rather than chosen. Goes
% through the steamProps wrapper like everything else, so XSteam and its
% bar units stay contained in that one file.
P = steamProps();
cfg.Pcond = P.Psat(cfg.Tcond);  % condenser pressure, kPa

% Critical pressure, read out of the steam tables rather than hardcoded.
% This is the hard physical ceiling - above it there is no vapor dome and
% the cycle stops being a subcritical Rankine cycle at all.
cfg.Pcrit   = P.Pcrit;            % ~22064 kPa

cfg.Pext    = sort(cfg.Pext(:)', 'descend'); % extraction pressures, high->low
cfg.N       = numel(cfg.Pext);               % number of extractions / FWHs

end
