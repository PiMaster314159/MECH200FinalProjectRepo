function R = cycleSolve(cfg)
% CYCLESOLVE    Solve a reheat-regenerative Rankine cycle with N open
% feedwater heaters.
%
% Handles any number of heaters at any pressures, with reheat anywhere in
% the expansion or absent entirely. Everything is per kg entering the first
% turbine; mass flow only shows up at the very end.
%
% Returns R with fields:
%   R.eta       thermal efficiency
%   R.mdot      mass flow, kg/s
%   R.y         extraction fractions (same order as cfg.Pext)
%   R.x_exit    LP exhaust quality
%   R.states    table of every state, in expansion/feedwater order
%   R.sigma     per-component entropy generation, kJ/kg-K
%   R.checks    residuals of the three conservation tests
%   R.ok        true if the config is physically valid
%
% -------------------------------------------------------------------------
% MASS FRACTION CONVENTION
%   Heaters are numbered 1 = highest pressure (last one before the steam generator)
%   F(i) = flow leaving heater i = 1 - sum(y(1:i-1)), so F(1) = 1
%   Heater i inlets: y(i) of steam at Pext(i), plus (F(i)-y(i)) of feedwater
% -------------------------------------------------------------------------

P       = steamProps();
tol     = 1e-6;
N       = cfg.N;
R.ok    = true; R.msg = '';

% ===== Validity ==========================================================
% Bail out early on a config that is not physically feasible, so the sweeps
% and the optimizer can skip it instead of chasing garbage numbers.

% Ensure proper pressure gradient
if any(diff([cfg.Psg cfg.Pext cfg.Pcond]) >= 0)
    R.ok = false; R.msg = 'pressures not strictly descending';
    R.eta = NaN; return
end

% Ensure reheat pressure less than steam generator, greater than condenser
if ~isempty(cfg.Prh) && (cfg.Prh >= cfg.Psg || cfg.Prh <= cfg.Pcond)
    R.ok = false; R.msg = 'reheat pressure out of range';
    R.eta = NaN; return
end

% ===== Feedwater train ===================================================
% N+1 pumps: Pcond -> Pext(N) -> Pext(N-1) -> ... -> Pext(1) -> Psg
pumpFrom    = [cfg.Pcond, fliplr(cfg.Pext)];
pumpTo      = [fliplr(cfg.Pext), cfg.Psg];
nP          = N + 1;

h_pumpIn    = zeros(1,nP);  h_pumpOut = zeros(1,nP); % Initialize pump enthalpies
s_pumpIn    = zeros(1,nP);  s_pumpOut = zeros(1,nP); % Initialize pump entropies

% Loop through each pump
for j = 1:nP
    % Inlet is always saturated liquid - either the condenser exit or an
    % OFWH exit - so pressure alone fixes the enthalpy and entropy
    h_pumpIn(j) = P.hf(pumpFrom(j));
    s_pumpIn(j) = P.sf(pumpFrom(j));

    % Ideal (isentropic) exit enthalpy. Exact route is an XSteam lookup at
    % the exit pressure and the inlet entropy; otherwise use the
    % incompressible-liquid approximation w = vf*dP
    if cfg.pumpExact
        hs = P.h_ps(pumpTo(j), s_pumpIn(j));
    else
        hs = h_pumpIn(j) + P.vf(pumpFrom(j)) * (pumpTo(j) - pumpFrom(j));
    end

    % Account for isentropic efficiency of pump - real pump takes MORE work
    % than ideal, so the ideal enthalpy rise gets divided by eta_p
    h_pumpOut(j) = h_pumpIn(j) + (hs - h_pumpIn(j)) / cfg.eta_p;
    s_pumpOut(j) = P.s_ph(pumpTo(j), h_pumpOut(j));
end

% Feedwater entering heater i comes from pump index N+1-i. The heaters are
% numbered high pressure first, the pumps low pressure first, so the
% indexing runs backwards between the two.
hFeedIn = zeros(1,N);  sFeedIn = zeros(1,N); % Initialize enthalpy, entropy arrays
for i = 1:N
    hFeedIn(i) = h_pumpOut(N+1-i);
    sFeedIn(i) = s_pumpOut(N+1-i);
end

% Final pump exit -> steam generator
hSteamGenIn = h_pumpOut(nP);
sSteamGenIn = s_pumpOut(nP);

% ===== Expansion =========================================================
% Breakpoints: every extraction pressure plus the reheat pressure,
% descending. A shared pressure (cfg.Prh equal to one of cfg.Pext) appears
% only once, and extraction is taken there BEFORE reheating.
bp = cfg.Pext;  % working copy of the breakpoints - Prh may get spliced in

% If the cycle is reheated and Prh is not already one of the extraction
% pressures, insert it so the expansion stops there too
if ~isempty(cfg.Prh) && ~any(abs(bp - cfg.Prh) < tol)
    bp = sort([bp cfg.Prh], 'descend');
end
pathP = [cfg.Psg, bp, cfg.Pcond]; % Pressures the expansion walks through
nSeg  = numel(pathP) - 1;

h = P.h_pT(cfg.Psg, cfg.Tmax); % Enthalpy leaving the superheater
s = P.s_pT(cfg.Psg, cfg.Tmax); % Entropy leaving the superheater
hTurbIn = h;  sTurbIn = s;     % Same state = first turbine inlet, kept for q_steamGen

% Initialize turbine segment properties
segIn = zeros(1,nSeg); segOut = zeros(1,nSeg);
sSegIn = zeros(1,nSeg); sSegOut = zeros(1,nSeg);
segExitP = zeros(1,nSeg);

% Extraction enthalpies + entropies, filled in as the expansion passes each
% extraction pressure. NaN placeholders so a missed one is obvious.
hExt = nan(1,N);  sExt = nan(1,N);
hRhIn = NaN; hRhOut = NaN; sRhIn = NaN; sRhOut = NaN; Prh_used = NaN;

% Walk the expansion one turbine segment at a time. h and s carry over from
% the previous exit, so each segment starts where the last one ended.
for k = 1:nSeg
    Pout = pathP(k+1); % Exit pressure of this segment

    % Segment inlet is whatever came out of the segment above (or the
    % superheater, on the first pass)
    segIn(k) = h;  sSegIn(k) = s;  segExitP(k) = Pout;

    hs  = P.h_ps(Pout, s);          % Ideal exit enthalpy
    h   = h - cfg.eta_t * (h - hs); % Real enthalpy - turbine gets only eta_t of the ideal drop
    s   = P.s_ph(Pout, h);          % Real segment exit entropy

    segOut(k) = h;  sSegOut(k) = s; % Store the real exit state

    % Is there an extraction at this segment's exit pressure? If so, the
    % bleed leaves at exactly this state
    idx = find(abs(cfg.Pext - Pout) < tol, 1);
    if ~isempty(idx)
        hExt(idx) = h;  sExt(idx) = s;
    end

    % Is the reheater at this pressure, and not already used? Order matters
    % here - this sits after the extraction block, so at a shared pressure
    % the bleed is taken from the HP exhaust, not from reheated steam
    if ~isempty(cfg.Prh) && abs(Pout - cfg.Prh) < tol && isnan(hRhIn)
        % State entering the reheater, plus the pressure it happened at
        hRhIn = h;  sRhIn = s;  Prh_used = Pout;
        % Reheat is isobaric, back up to Trh
        h = P.h_pT(Pout, cfg.Trh);
        s = P.s_pT(Pout, cfg.Trh);
        % State leaving the reheater - this feeds the next segment
        hRhOut = h; sRhOut = s;
    end
end

% Enthalpy + entropy at exit of expansion
hExhaust = h;  sExhaust = s;
% Quality at end of expansion - this is what the xmin constraint watches
R.x_exit = P.x_ph(cfg.Pcond, hExhaust);

% ===== Property range guard ==============================================
% XSteam says "outside the range I cover" by returning NaN instead of
% raising an error, and that NaN then walks silently into eta and the
% conservation checks, which come back NaN while R.ok is still true. A
% sweep that hits it just stops drawing and says nothing about why.
%
% The usual culprit is temperature. IF-97 only defines its high temperature
% region (800-2000 degC) BELOW 10 MPa, so asking for 1200 degC at 10 MPa or
% above returns NaN. Catch it here and fail loudly instead.
if any(~isfinite([hTurbIn sTurbIn segOut sSegOut hExhaust sExhaust ...
                  h_pumpOut s_pumpOut]))
    R.ok = false;
    R.msg = sprintf(['property lookup returned NaN - out of XSteam range ' ...
        '(IF-97 needs P < 10 MPa above 800 degC; here Psg = %.0f kPa, ' ...
        'Tmax = %.0f degC)'], cfg.Psg, cfg.Tmax);
    R.eta = NaN; return
end

% ===== Extraction fractions ==============================================
% Solved top down: y(i) depends only on hExt(i), hFeedIn(i) and F(i), so no
% iteration is needed. That is the payoff of open heaters - the exit is
% saturated liquid, so each heater balance has exactly one unknown.
y = zeros(1,N);
F = zeros(1,N+1);   F(1) = 1; % Start at uninterrupted flow

% Loop through each feedwater heater + extraction point
for i = 1:N
    % Heater exit is saturated liquid at the extraction pressure
    hSat  = P.hf(cfg.Pext(i));

    % Energy balance on the heater, solved for the bleed fraction:
    % y*hExt + (F-y)*hFeed = F*hSat
    y(i)  = F(i) * (hSat - hFeedIn(i)) / (hExt(i) - hFeedIn(i));

    % Whatever is left carries on to the next turbine segment
    F(i+1) = F(i) - y(i);
end
% Assign output extraction/flow fractions
R.y = y;  R.F = F;

% Ensure that all fractions are valid - a heater asking for more steam than
% exists means the pressures are badly matched, not that the math is wrong
if any(y < 0) || any(y > 1) || F(end) <= 0
    R.ok = false; R.msg = 'nonphysical extraction fractions';
    R.eta = NaN; return
end

% ===== Flow fraction in each segment =====================================
% Segment k carries whatever flow has not been bled off ABOVE its exit.
% The inequality is strictly greater than on purpose: a bleed taken at
% exactly segExitP(k) leaves at the END of segment k, so that steam still
% did work inside the segment. Using >= would quietly undercount HP turbine
% work. The +tol guards float equality when Prh == Pext(1).
segFrac = zeros(1,nSeg);
for k = 1:nSeg
    segFrac(k) = 1 - sum(y(cfg.Pext > segExitP(k) + tol));
end

% Flow fraction through the reheater. Note the -tol instead of +tol: a
% bleed at exactly Prh is taken before the steam reaches the reheater, so
% here it DOES get subtracted.
if ~isnan(Prh_used)
    fracRh = 1 - sum(y(cfg.Pext > Prh_used - tol));
else
    fracRh = 0; % No reheater in this config, so nothing flows through one
end

% Pump j feeds heater i = N+1-j and so carries F(i+1). The last pump sits
% after every heater has had its bleed, so it carries the full 1 kg back to
% the steam generator.
pumpFrac = zeros(1,nP);
for j = 1:N
    pumpFrac(j) = F(N+2-j);
end
pumpFrac(nP) = 1;

% ===== Energy balances ===================================================
% Each term is weighted by the fraction of the 1 kg basis actually flowing
% through that component.

% Work produced by the turbines, summed over each segment
wTurb = sum(segFrac .* (segIn - segOut));
% Work required by each pump
wPump = sum(pumpFrac .* (h_pumpOut - h_pumpIn));
% Net work
wNet  = wTurb - wPump;

% Heat transfer into the system from the hot reservoir. Full 1 kg goes
% through the steam generator, so no fraction on this one.
qSteamGen = hTurbIn - hSteamGenIn;
% Initialize reheat to zero
qReheat = 0;

% If there is a reheat, add to input heat
if ~isnan(hRhIn), qReheat = fracRh * (hRhOut - hRhIn); end
qIn  = qSteamGen + qReheat;

% Heat transfer out of the system to the cold reservoir. Only the steam
% that survived every extraction reaches the condenser.
qOut = F(end) * (hExhaust - P.hf(cfg.Pcond));

% Assign output details
R.wTurb = wTurb;    R.wPump = wPump;    R.wNet = wNet;
R.qIn = qIn;        R.qOut = qOut;
R.eta = wNet / qIn;
R.mdot = cfg.Wnet / wNet;           % Scale the 1 kg basis up to 150 MW
R.etaCarnot = 1 - cfg.TL/cfg.TH;    % Benchmark between the two reservoirs
R.etaII = R.eta / R.etaCarnot;      % Second-law efficiency

% ===== Entropy generation ================================================
% One sigma per component, all per kg of the basis flow and all weighted
% the same way as the energy terms above. Every one should come out >= 0.
sig = struct();

% Steam generator: entropy the steam picks up, minus the entropy that arrived with
% the heat. The Q/TH term uses the RESERVOIR temperature, not the steam
% temperature, which is exactly why this term dominates the whole cycle.
sig.steamGen = (sTurbIn - sSteamGenIn) - qSteamGen/cfg.TH;

% Reheater: same balance, on the fraction of flow that reaches it
if ~isnan(hRhIn)
    sig.reheater = fracRh*(sRhOut - sRhIn) - qReheat/cfg.TH;
else
    sig.reheater = 0;
end

% Turbine sigmas - adiabatic, so generation is just the entropy rise
for k = 1:nSeg
    sig.(sprintf('turb%d',k)) = segFrac(k) * (sSegOut(k) - sSegIn(k));
end

% Pump sigmas - also adiabatic, same form as the turbines
for j = 1:nP
    sig.(sprintf('pump%d',j)) = pumpFrac(j) * (s_pumpOut(j) - s_pumpIn(j));
end

% FWH sigmas - adiabatic mixing chamber, so it is one stream out minus two
% streams in. Generation here comes from mixing at different temperatures.
for i = 1:N
    sOut = F(i) * P.sf(cfg.Pext(i));
    sIn  = y(i)*sExt(i) + (F(i)-y(i))*sFeedIn(i);
    sig.(sprintf('fwh%d',i)) = sOut - sIn;
end

% Condenser: entropy the steam gives up, plus what the cold reservoir
% receives. With dTapproach = 0 the two cancel and this comes out at 0,
% which shows condenser irreversibility is purely a finite-dT effect.
sig.condenser = F(end)*(P.sf(cfg.Pcond) - sExhaust) + qOut/cfg.TL;

% Assign output
R.sigma = sig;

% Total Sigma
sigTot = sum(struct2array_compat(sig));
R.sigmaTotal = sigTot;

% Lost work, by Gouy-Stodola - the work potential the cycle threw away
R.lostWork   = cfg.TL * sigTot;

% ===== Conservation checks ===============================================
% All three should come back at ~0, with minSigma at >= 0.
R.checks.firstLaw  = qIn - qOut - wNet;                     % energy conserved
R.checks.entropy   = sigTot - (qOut/cfg.TL - qIn/cfg.TH);   % entropy is a property
R.checks.minSigma  = min(struct2array_compat(sig));         % second law, per component

% ===== State table =======================================================
% stateIdx carries the row numbers of the states that pair up across a
% feedwater heater - extraction i leaves the turbine and comes back as the
% exit of heater i. The solver does not need it, but plotCycle does, and
% working it out here beats pattern matching the labels later.
[R.states, R.stateIdx] = buildStateTable(cfg, P, hTurbIn, sTurbIn, ...
    segIn, segOut, sSegIn, sSegOut, segExitP, hRhIn, hRhOut, sRhIn, ...
    sRhOut, Prh_used, h_pumpIn, h_pumpOut, s_pumpIn, s_pumpOut, ...
    pumpFrom, pumpTo, segFrac, pumpFrac, fracRh);

end

% =========================================================================
function a = struct2array_compat(s)
% Flattens the sigma struct into a row vector so it can be summed and
% sorted. Assumes every field is a scalar, which holds for R.sigma.
    c = struct2cell(s);
    a = cell2mat(c(:))';
end

% =========================================================================
function [T, idx] = buildStateTable(cfg, P, hIn, sIn, segIn, segOut, ...
    sSegIn, sSegOut, segExitP, hRhIn, hRhOut, sRhIn, sRhOut, Prh_used, ...
    hpIn, hpOut, spIn, spOut, pumpFrom, pumpTo, segFrac, pumpFrac, fracRh)
% Builds the state table IN FLOW ORDER, starting at the condenser exit and
% walking the whole loop back round to it. Since the order is the flow
% order, the row index doubles as the state number on the P-v, T-v and T-s
% diagrams - state k connects to state k+1, and the last wraps back to
% state 1. plotCycle.m relies on that, so the rows must not be reordered.

% One array per column, grown a row at a time by addState below
Loc = {};  Pv = []; Tv = []; Hv = []; Sv = []; Xv = []; Vv = []; Fv = [];

nP = numel(pumpFrom);

% Row numbers of the two states that sit either side of each heater
idx.ext     = nan(1, cfg.N);   % where the bleed leaves the turbine
idx.fwhExit = nan(1, cfg.N);   % where it comes back out as saturated liquid

% Feedwater side: condenser exit, then each pump inlet/outlet pair. A pump
% inlet doubles as the exit of the condenser or the heater feeding it, so
% those are one state and not two.
for j = 1:nP
    if j == 1
        inLab = 'condenser exit / pump1 in';
    else
        inLab = sprintf('FWH%d exit / pump%d in', nP+1-j, j);
    end
    addState(inLab, pumpFrom(j), hpIn(j), spIn(j), pumpFrac(j));
    if j > 1, idx.fwhExit(nP+1-j) = numel(Pv); end

    if j == nP
        outLab = sprintf('pump%d exit / steam gen in', j);
    else
        outLab = sprintf('pump%d exit / FWH%d in', j, nP-j);
    end
    addState(outLab, pumpTo(j), hpOut(j), spOut(j), pumpFrac(j));
end

% Superheater exit / first turbine inlet. We record where this lands so the
% whole table can be rotated to start here - see the renumbering below.
addState('superheater exit / turbine in', cfg.Psg, hIn, sIn, 1);
iTurbIn = numel(Pv);

% Steam side: one row per segment exit, with the reheater exit slotted in
% right after the segment that fed it
for k = 1:numel(segOut)
    % Which extraction, if any, is taken at this segment exit? Named idx2
    % so it does not collide with the idx struct of row numbers above.
    idx2 = find(abs(cfg.Pext - segExitP(k)) < 1e-6, 1);
    if k == numel(segOut)
        lab = 'LP turbine exhaust / condenser in';
    elseif ~isempty(idx2)
        lab = sprintf('turbine exhaust / extraction %d', idx2);
    else
        lab = 'turbine section exit';
    end
    addState(lab, segExitP(k), segOut(k), sSegOut(k), segFrac(k));
    if ~isempty(idx2), idx.ext(idx2) = numel(Pv); end

    % The reheater carries fracRh, NOT segFrac(k). Any bleed taken at the
    % reheat pressure leaves before the steam reaches the reheater, so the
    % two differ whenever the reheat shares a pressure with an extraction.
    if ~isnan(Prh_used) && abs(segExitP(k)-Prh_used) < 1e-6
        addState('reheater exit', Prh_used, hRhOut, sRhOut, fracRh);
    end
end

% Renumber so state 1 is the steam generator exit, which is how we number
% the cycle everywhere else: the steam path runs 1 -> condenser, then the
% feedwater train carries on back to the steam generator. This is only a
% rotation, so "row k flows into row k+1, and the last wraps to row 1"
% still holds and plotCycle keeps working unchanged.
ord = [iTurbIn:numel(Pv), 1:iTurbIn-1];
Loc = Loc(ord);  Pv = Pv(ord);  Hv = Hv(ord);  Sv = Sv(ord);  Fv = Fv(ord);

% The heater pairings are stored as row numbers, so they move too
newPos(ord) = 1:numel(ord);
idx.ext(~isnan(idx.ext))         = newPos(idx.ext(~isnan(idx.ext)));
idx.fwhExit(~isnan(idx.fwhExit)) = newPos(idx.fwhExit(~isnan(idx.fwhExit)));

% Temp, quality and specific volume of each state, backed out from (P,h)
% once at the end. v is what the P-v and T-v diagrams are plotted against.
for n = 1:numel(Pv)
    Tv(n) = P.T_ph(Pv(n), Hv(n));
    Xv(n) = P.x_ph(Pv(n), Hv(n));
    Vv(n) = P.v_ph(Pv(n), Hv(n));
end

T = table((1:numel(Pv))', Loc(:), Pv(:), Tv(:), Vv(:), Hv(:), Sv(:), ...
    Xv(:), Fv(:), 'VariableNames', ...
    {'state','location','P_kPa','T_C','v','h','s','x','flowFrac'});

    % ---------------------------------------------------------------------
    function addState(loc, p, h, s, f)
    % Appends one row to the column arrays above. NESTED on purpose - it
    % shares the parent workspace, so it can actually grow those arrays.
    % An anonymous function cannot, since it captures by value and would
    % just be writing to its own copies.
        Loc{end+1} = loc;
        Pv(end+1)  = p;
        Hv(end+1)  = h;
        Sv(end+1)  = s;
        Fv(end+1)  = f;
    end
    % T, x and v are filled in afterwards, so addState does not need them
end
