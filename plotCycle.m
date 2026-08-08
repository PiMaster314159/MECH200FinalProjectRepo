function figs = plotCycle(cfg, R)
% PLOTCYCLE  Draw the P-v, T-v and T-s diagrams for a solved cycle.
%
%   figs = plotCycle(cfg, R)   with R from cycleSolve(cfg)
%
% Produces the three figures the assignment asks for: the process walked
% all the way round the loop, the vapor dome underneath it, and every state
% labeled with the number it carries in R.states.
%
% HOW THE PROCESS LINES ARE BUILT
% Nothing here is a straight line between two states, because a straight
% line is not the process - the steam generator leg would cut across the
% dome instead of following its isobar. Every leg is re-solved at 80
% intermediate pressures using the SAME model cycleSolve used, and that
% curve is what gets drawn.
%
% Each leg is classified by what the pressure does between its endpoints:
%   P constant -> isobaric heat exchange (steam gen, reheater, condenser, FWH)
%   P falling  -> turbine expansion, re-solved with cfg.eta_t at each step
%   P rising   -> pump, re-solved with cfg.eta_p at each step
%
% In all three cases the intermediate states apply the isentropic
% efficiency to the PARTIAL process measured from the leg INLET. That
% matters: it reproduces both endpoints exactly, so the drawn curve is
% guaranteed to pass through the states the solver computed. Applying the
% efficiency step by step instead, each one referenced to the previous
% state, pulls about 6% more work out of the LP expansion and misses the
% endpoint completely.
%
% That classification is the only topology knowledge this file has, which
% is why it works unchanged for any heater count, with or without reheat.
%
% DOME CROSSINGS
% Marked with small hollow circles. They are not states, so they do not get
% numbered.

P = steamProps();
S = R.states;
n = height(S);

% ===== 1. The vapor dome =================================================
% Build the dome by sampling saturation temperature. Two sweeps: one spread
% out across the low temperatures, and a second packed in tight near the
% critical point, since that is where both sides of the dome turn sharply.
% Sampling evenly would round off the top.
Tmin  = 1;
Tfar  = linspace(Tmin, P.Tcrit - 5, 300); % Temps far from crit temp
Tnear = P.Tcrit - logspace(log10(5), log10(0.02), 120); % Temps close to crit temp
Tdome = unique([Tfar, Tnear]); % Combination of the y-values

pd = arrayfun(@(t) P.Psat(t), Tdome); % Transcribe temps to corresponding sat pressures
% Corresponding v and s values to sat pressures
vfd = arrayfun(@(p) P.vf(p), pd);   vgd = arrayfun(@(p) P.vg(p), pd);
sfd = arrayfun(@(p) P.sf(p), pd);   sgd = arrayfun(@(p) P.sg(p), pd);

% Walk up the liquid branch and back down the vapor branch so the dome is
% one continuous curve
domeT = [Tdome, fliplr(Tdome)];
domeP = [pd,    fliplr(pd)];
domeV = [vfd,   fliplr(vgd)];
domeS = [sfd,   fliplr(sgd)];

% ===== 2. The process legs ===============================================
% Compute each process leg
legs = buildLegs(cfg, P, S, R.stateIdx);

% Dome crossings, for the hollow markers
% Find if/where each process crosses the dome
cross = findCrossings(P, legs);

% ===== 3. Draw ===========================================================
% Create 3 figs
figs = gobjects(1,3);

% Left on auto, the volume axes stop at 1e-3 and jam the whole feedwater
% side of the cycle against the left spine. One extra decade of empty space
% makes that side readable.
vFloor = 1e-4;

% Legend corners are pinned rather than left on 'best'. Once the bleed
% branches went in there was no corner empty on all three diagrams, and
% 'best' kept parking the box on top of the condenser line.
figs(1) = drawOne('P-v diagram', ...
    domeV, domeP, legs, 'v', 'P', cross, ...
    'specific volume v [m^3/kg]', 'pressure P [kPa]', true, true, S, ...
    vFloor, 'northeast');

figs(2) = drawOne('T-v diagram', ...
    domeV, domeT, legs, 'v', 'T', cross, ...
    'specific volume v [m^3/kg]', 'temperature T [\circC]', true, false, S, ...
    vFloor, 'northeast');

figs(3) = drawOne('T-s diagram', ...
    domeS, domeT, legs, 's', 'T', cross, ...
    'specific entropy s [kJ/kg-K]', 'temperature T [\circC]', false, false, S, ...
    [], 'northwest');

end

% =========================================================================
function legs = buildLegs(cfg, P, S, sIdx)
% One entry per process, each holding the intermediate points that make up
% the curve.
%
% The MAIN LOOP legs come first: leg k runs from state k to state k+1, and
% the last wraps back round to state 1. Then the EXTRACTION BLEEDS, which
% are branches rather than part of the loop - steam leaves the turbine
% partway down and comes back as the saturated liquid exit of the heater it
% fed.

n = height(S);
m = 80;                       % points per leg
legs = struct('P',{},'T',{},'v',{},'s',{},'h',{},'from',{},'to',{},'kind',{});

% Main loop: state k to state k+1, with the last wrapping back to state 1
pairs = [ (1:n)', [2:n, 1]' ];
kinds = repmat({''}, n, 1);     % blank = main loop, 'bleed' = branch

% Then one branch per heater, from where the bleed leaves the turbine to
% where it rejoins as the heater exit. cycleSolve hands us those row pairs
for i = 1:numel(sIdx.ext)
    if ~isnan(sIdx.ext(i)) && ~isnan(sIdx.fwhExit(i))
        pairs(end+1,:) = [sIdx.ext(i), sIdx.fwhExit(i)];  %#ok<AGROW>
        kinds{end+1}   = 'bleed';                         %#ok<AGROW>
    end
end

for k = 1:size(pairs,1)
    a = pairs(k,1);             % leg starts here
    b = pairs(k,2);             % and ends here

    Pa = S.P_kPa(a);  Pb = S.P_kPa(b);  % what the pressure does decides
    ha = S.h(a);      hb = S.h(b);      % which of the three cases we are in
    sa = S.s(a);

    if abs(Pa - Pb) < 1e-6
        % Isobaric heat exchange. Sweeping enthalpy at fixed pressure walks
        % the state through the dome and out the other side, which is what
        % the steam generator line should look like. Bleeds are isobaric
        % too and keep their own name only so they can be drawn dashed.
        if isempty(kinds{k}), kind = 'isobaric'; else, kind = kinds{k}; end
        pp = Pa * ones(1,m);
        hh = linspace(ha, hb, m);       % walk h, hold P

    elseif Pb < Pa
        % Turbine. eta_t applied to the partial expansion at each step
        kind = 'turbine';
        pp = linspace(Pa, Pb, m);
        hh = zeros(1,m);
        for i = 1:m
            hs = P.h_ps(pp(i), sa);             % ideal enthalpy here
            hh(i) = ha - cfg.eta_t * (ha - hs); % real drop is eta_t of it
        end

    else
        % Pump. Mirror of the turbine - a real pump absorbs MORE than the
        % ideal one, so we divide by eta_p instead of multiplying by eta_t
        kind = 'pump';
        pp = linspace(Pa, Pb, m);
        hh = zeros(1,m);
        for i = 1:m
            hs = P.h_ps(pp(i), sa);             % ideal enthalpy here
            hh(i) = ha + (hs - ha) / cfg.eta_p; % real rise costs more
        end
    end

    % Every leg is built as (P,h) pairs, so T, s and v all come from the
    % same two properties and cannot disagree with each other
    legs(end+1).P = pp;                                       %#ok<AGROW>
    legs(end).h    = hh;
    legs(end).T    = arrayfun(@(p,h) P.T_ph(p,h), pp, hh);    % for T-s, T-v
    legs(end).s    = arrayfun(@(p,h) P.s_ph(p,h), pp, hh);    % for T-s
    legs(end).v    = arrayfun(@(p,h) P.v_ph(p,h), pp, hh);    % for P-v, T-v
    legs(end).from = a;
    legs(end).to   = b;
    legs(end).kind = kind;      % decides color and line style when drawn
end
end

% =========================================================================
function cross = findCrossings(P, legs)
% Finds where a leg passes through the saturated liquid or vapor line. We
% check every leg, not just the isobaric ones, since a turbine leg that
% ends wet entered the dome partway down and we want that crossing too.

cross = struct('P',{},'T',{},'v',{},'s',{});

% A leg that STARTS on the dome boundary is not crossing it. Every pump
% inlet and heater exit is a saturated liquid, so h sits exactly on hf
% there, and round-off in the first step alone was enough to draw a false
% crossing. Requiring the state to clear the edge by hTol on both sides of
% the step kills those without touching a real crossing, where the steps
% are several kJ/kg wide.
hTol = 0.1;     % kJ/kg

for k = 1:numel(legs)
    L = legs(k);
    for i = 1:numel(L.h)-1
        p = L.P(i);
        hf = P.hf(p);  hg = P.hg(p);    % the two dome edges at this P
        for hEdge = [hf hg]
            % Did this step straddle the edge, and clear it on both sides?
            if abs(L.h(i) - hEdge) > hTol && abs(L.h(i+1) - hEdge) > hTol ...
                    && (L.h(i) - hEdge) * (L.h(i+1) - hEdge) < 0
                % Linear interpolation is plenty - steps are small and this
                % is a marker, not a reported number
                f = (hEdge - L.h(i)) / (L.h(i+1) - L.h(i));
                cross(end+1).P = L.P(i) + f*(L.P(i+1)-L.P(i));  %#ok<AGROW>
                cross(end).T   = L.T(i) + f*(L.T(i+1)-L.T(i));
                cross(end).v   = L.v(i) + f*(L.v(i+1)-L.v(i));
                cross(end).s   = L.s(i) + f*(L.s(i+1)-L.s(i));
            end
        end
    end
end
end

% =========================================================================
function f = drawOne(name, domeX, domeY, legs, fx, fy, cross, ...
                     xlab, ylab, logx, logy, S, xFloor, legLoc)
% Draws one of the three diagrams. fx/fy name which field of the leg
% structs goes on which axis, so the same code draws all three.

f = figure('Name', name, 'Color', 'w');
ax = axes(f); hold(ax, 'on'); box(ax, 'on');

% Dome goes down first so the process lines draw on top of it
plot(ax, domeX, domeY, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2, ...
    'DisplayName', 'vapor dome');

% Process legs. Work devices get their own color so the cycle reads
% clearly, and bleeds are dashed since they branch off the main loop
col = struct('isobaric',[0.85 0.33 0.10], ...   % heat exchangers
             'turbine', [0.00 0.45 0.74], ...   % work out
             'pump',    [0.47 0.67 0.19], ...   % work in
             'bleed',   [0.49 0.18 0.56]);      % branches off the loop
sty = struct('isobaric','-','turbine','-','pump','-','bleed','--');
nameOf = struct('isobaric','isobaric','turbine','turbine', ...
                'pump','pump','bleed','extraction bleed');

% There are several legs of each kind, so only the first one of each gets a
% legend entry. The rest are hidden or the legend fills the whole figure
shown = struct('isobaric',false,'turbine',false,'pump',false,'bleed',false);
for k = 1:numel(legs)
    L = legs(k);
    if shown.(L.kind)
        nm = '';  vis = 'off';
    else
        nm = nameOf.(L.kind);  vis = 'on';  shown.(L.kind) = true;
    end
    plot(ax, L.(fx), L.(fy), sty.(L.kind), 'Color', col.(L.kind), ...
        'LineWidth', 1.6, 'DisplayName', nm, 'HandleVisibility', vis);
end

% Dome crossings - drawn because the diagrams need them, unnumbered
% because the assignment says they are not states
if ~isempty(cross)
    plot(ax, [cross.(fx)], [cross.(fy)], 'o', 'MarkerSize', 5, ...
        'MarkerEdgeColor', [0.3 0.3 0.3], 'MarkerFaceColor', 'w', ...
        'LineWidth', 1, 'DisplayName', 'dome crossing');
end

% State points. The legs and the states table spell the pressure and
% temperature columns differently, so map across
tcol = @(f) subsref(struct('P','P_kPa','T','T_C','v','v','s','s'), ...
                    substruct('.', f));
sx = S.(tcol(fx));  sy = S.(tcol(fy));
plot(ax, sx, sy, 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'k', ...
    'DisplayName', 'states');

if logx, set(ax,'XScale','log'); end
if logy, set(ax,'YScale','log'); end

% Widen the left of the axis. Has to happen BEFORE placeLabels, which
% normalizes against the final limits
if ~isempty(xFloor)
    xl = xlim(ax);
    xlim(ax, [xFloor, xl(2)]);
end

% Number the states. Several sit almost on top of each other, so a fixed
% offset would stack the numbers illegibly
placeLabels(ax, sx, sy, S.state, logx, logy);

grid(ax, 'on');
xlabel(ax, xlab); ylabel(ax, ylab);
title(ax, name);
legend(ax, 'Location', legLoc);
hold(ax, 'off');
end

% =========================================================================
function placeLabels(ax, x, y, nums, logx, logy)
% Puts a number next to each state without letting the numbers pile up.
%
% Works in NORMALIZED axis coordinates, 0-1 across the plot box, since that
% is the only space where "these two labels overlap" means anything - the
% raw data spans five orders of magnitude on the volume axis. For each
% state we try positions further and further out and take the first one
% clear of every label already placed and of every state marker.

xl = xlim(ax);  yl = ylim(ax);
to  = @(v, lim, isLog) norml(v, lim, isLog);     % data -> 0-1
from = @(u, lim, isLog) denorm(u, lim, isLog);   % 0-1 -> data

nx = to(x, xl, logx);   ny = to(y, yl, logy);    % states in 0-1 space

ang = deg2rad([45 315 135 225 90 270 0 180]);  % directions to try, in order
rad = [0.045 0.075 0.105 0.140];               % how far out to push

placedX = [];  placedY = [];
for i = 1:numel(x)
    best = [nx(i)+0.032, ny(i)+0.028];   % fallback if nothing is clear
    for r = rad
        found = false;
        for a = ang
            cx = nx(i) + r*cos(a);
            cy = ny(i) + r*sin(a);
            if cx < 0.02 || cx > 0.98 || cy < 0.02 || cy > 0.98
                continue                  % keep labels inside the axes
            end
            % Clear of other labels, and of every state marker?
            okLab = isempty(placedX) || ...
                min(hypot(placedX-cx, placedY-cy)) > 0.050;
            okPts = min(hypot(nx-cx, ny-cy)) > 0.028;
            if okLab && okPts
                best = [cx cy];  found = true;  break
            end
        end
        if found, break, end
    end
    placedX(end+1) = best(1);  %#ok<AGROW>
    placedY(end+1) = best(2);  %#ok<AGROW>

    text(ax, from(best(1), xl, logx), from(best(2), yl, logy), ...
        sprintf('%d', nums(i)), 'FontSize', 9, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Clipping', 'on');
end
end

function u = norml(v, lim, isLog)
if isLog
    u = (log10(v) - log10(lim(1))) / (log10(lim(2)) - log10(lim(1)));
else
    u = (v - lim(1)) / (lim(2) - lim(1));
end
end

function v = denorm(u, lim, isLog)
if isLog
    v = 10.^(log10(lim(1)) + u*(log10(lim(2)) - log10(lim(1))));
else
    v = lim(1) + u*(lim(2) - lim(1));
end
end
